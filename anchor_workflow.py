"""Single-pattern, operator-gated workflow. No sequential refinement is claimed."""
import copy,json,uuid,traceback
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from app_info import APP_NAME, VERSION
from engine import G2,default_instrument,snapshot,validate,write_json
from diffraction_input import XRD_SUFFIXES,read_diffraction
from visual_gate import AutoGate,HumanGate,Cancelled,digest,append_log
from xrdml import wavelength_parameters
from instrument_presets import inspect_instrument,sha256,wavelength_warning
from phase_inputs import ordered_cifs
from GSASII import GSASIIlattice as lattice,GSASIIspc as space

GROUPS=['background','zero','scale','cell','gaussian']
LABELS={'background':'背景','zero':'零点','scale':'比例因子','cell':'晶胞','gaussian':'Gaussian U/V/W',
        'gaussian_w':'Gaussian W 预精修','lorentzian':'Lorentzian X/Y','coordinates':'原子坐标','thermal':'同相共享 Uiso'}
PHASE_COLORS=['#078679','#b66c35','#7050a0','#0072B2','#CC5270','#626522','#B07800','#455B71']

def evidence_plot(p,folder,label,raw=False):
    folder=Path(folder);dest=folder/'evidence';dest.mkdir(exist_ok=True)
    identifier=label+'_'+uuid.uuid4().hex[:10]
    h=p.histograms()[0];x=np.asarray(h.getdata('X'));y=np.asarray(h.getdata('Yobs'))
    phases=p.phases() if raw else []
    lower_height=max(1,len(phases)/3)
    fig,axes=plt.subplots(2,1,figsize=(11,4.5+1.5*lower_height),sharex=True,gridspec_kw={'height_ratios':[3,lower_height]})
    axes[0].plot(x,y,lw=.8,color='#48657a',label='Observed')
    if raw:
        axes[0].set_title('Raw observations — no fit has been performed')
        ip=h.data['Instrument Parameters'][0];wave=ip['Lam1'][1] if 'Lam1' in ip else ip['Lam'][1]
        for index,ph in enumerate(phases):
            refs=G2.GenerateReflections(ph.data['General']['SpGrp'] if 'SpGrp' in ph.data['General'] else ph.data['General']['SGData']['SpGrp'],
                ph.data['General']['Cell'][1:7],TTmax=float(x.max()),wave=wave)
            pos=np.asarray([lattice.Dsp2pos(ip,r[3]) for r in refs])
            pos=pos[(pos>=x.min())&(pos<=x.max())]
            axes[1].vlines(pos,index+.1,index+.8,colors=PHASE_COLORS[index],lw=.6)
        axes[1].set_yticks([index+.45 for index in range(len(phases))],labels=[ph.name for ph in phases])
        axes[1].set_title('CIF-predicted reflection positions; NOT observed peak picking',fontsize=10)
        axes[1].set_ylabel('CIF rows')
    else:
        calc=np.asarray(h.getdata('Ycalc'));bg=np.asarray(h.getdata('Background'))
        axes[0].plot(x,calc,lw=.8,color='#d36b3d',label='Calculated');axes[0].plot(x,bg,lw=.7,color='#078679',label='Background')
        axes[1].plot(x,y-calc,lw=.7,color='#5864bb');axes[1].axhline(0,color='gray',lw=.5)
        axes[1].set_ylabel('Observed - calculated')
    axes[0].legend();axes[0].set_ylabel('Intensity');axes[1].set_xlabel('2 theta (degree)')
    fig.tight_layout();operator=dest/(identifier+'_operator.png');fig.savefig(operator,dpi=130)
    # VLM evidence deliberately has no angle, intensity or parameter value ticks.
    for ax in axes:ax.set_xticks([]);ax.set_yticks([])
    axes[1].set_xlabel('Low-angle side                         High-angle side')
    fig.tight_layout();blind=dest/(identifier+'_vlm.png');fig.savefig(blind,dpi=130);plt.close(fig)
    import shutil
    shutil.copyfile(operator,folder/'fit.png')
    entry={'id':identifier,'operator_path':str(operator.relative_to(folder)),'vlm_path':str(blind.relative_to(folder)),
           'sha256':digest(blind),'operator_sha256':digest(operator),'kind':'raw_observation_and_CIF_positions' if raw else 'fit_and_difference'}
    append_log(folder,{'event':'evidence_created',**entry})
    return [entry]

def configure(p,group,background_degree=6):
    h=p.histograms()[0]
    if group=='background':h.set_refinements({'Background':{'type':'chebyschev-1','no. coeffs':background_degree+1,'refine':True}})
    elif group=='zero':h.set_refinements({'Instrument Parameters':['Zero']})
    elif group=='scale':
        for ph in p.phases():ph.set_HAP_refinements({'Scale':True})
    elif group=='cell':
        for ph in p.phases():ph.set_refinements({'Cell':True})
    elif group in ['gaussian_w','gaussian','lorentzian']:
        names=['W'] if group=='gaussian_w' else (['U','V','W'] if group=='gaussian' else ['X','Y'])
        h.set_refinements({'Instrument Parameters':names})
        if group=='lorentzian':
            for param in names:
                p.set_Controls('parmMin',0.,':0:'+param);p.set_Controls('parmMax',1000.,':0:'+param)
    elif group=='coordinates':
        for ph in p.phases():ph.set_refinements({'Atoms':{'all':'X'}})
    elif group=='thermal':
        for ph in p.phases():
            if any(a.adp_flag!='I' for a in ph.atoms()):raise ValueError('本版仅支持各相共享的各向同性Uiso；不自动转换各向异性ADP')
            for a in ph.atoms():a.refinement_flags=('X' if 'X' in a.refinement_flags else '')+'U'
            names=[f'{ph.id}::AUiso:{i}' for i,a in enumerate(ph.atoms())]
            if len(names)>1:p.add_EquivConstr(names)
            for name in names:
                p.set_Controls('parmMin',0.,name);p.set_Controls('parmMax',.05,name)
    else:raise ValueError('Unknown parameter group')

def atomic_reference(p):
    return {ph.name:{'coords':np.array([a.coordinates for a in ph.atoms()]),'occupancy':[a.occupancy for a in ph.atoms()]} for ph in p.phases()}

def structural_checks(p,initial):
    errors=[]
    for ph in p.phases():
        ref=initial[ph.name]
        if [a.occupancy for a in ph.atoms()]!=ref['occupancy']:errors.append(ph.name+': 占位率被改变')
        coords=np.array([a.coordinates for a in ph.atoms()])
        if not np.isfinite(coords).all():errors.append(ph.name+': 坐标非有限');continue
        transform=lattice.cell2AB(ph.data['General']['Cell'][1:7])[0]
        delta=coords-ref['coords'];delta-=np.round(delta)
        if np.max(np.linalg.norm(delta@transform.T,axis=1))>.3:errors.append(ph.name+': 原子移动超过保守0.3Å界限')
        # Check symmetry-expanded short contacts without changing any coordinates.
        expanded=[]
        for xyz in coords:
            expanded.extend([np.asarray(v[0]) for v in space.GenAtom(xyz,ph.data['General']['SGData'])])
        expanded=np.array(expanded)
        if len(expanded)>2000:errors.append(ph.name+': 结构过大，短接触检查需人工处理');continue
        for i in range(len(expanded)):
            diff=expanded[i+1:]-expanded[i];diff-=np.round(diff)
            distances=np.linalg.norm(diff@transform.T,axis=1)
            if np.any((distances>1e-5)&(distances<.6)):
                errors.append(ph.name+': 对称扩展后存在小于0.6Å的短接触');break
    return errors


def hydrogen_retry_atoms(p,initial):
    """Only restrain H/D sites that demonstrably escaped the displacement guard."""
    fixed=[]
    for ph in p.phases():
        transform=lattice.cell2AB(ph.data['General']['Cell'][1:7])[0]
        for index,atom in enumerate(ph.atoms()):
            if atom.element not in {'H','D'}:continue
            delta=np.asarray(atom.coordinates)-initial[ph.name]['coords'][index]
            delta-=np.round(delta)
            moved=float(np.linalg.norm(transform@delta))
            if not np.isfinite(moved) or moved>.3:
                fixed.append({'phase':ph.name,'atom':atom.label,'index':index,'movement_angstrom':moved if np.isfinite(moved) else None})
    return fixed


def structure_eligibility(p,group,state,cells,initial_atoms):
    errors=validate(p,cells)+structural_checks(p,initial_atoms)
    missing=[g for g in GROUPS if g not in state['completed']]
    if missing:errors.append('基础精修组未全部通过：'+', '.join(missing))
    if not state.get('tolerant_mode',False) and abs(snapshot(p)['instrument']['Zero'])>.4:errors.append('零点接近边界，暂缓结构参数')
    if group=='thermal' and 'coordinates' not in state['completed']:errors.append('原子坐标组尚未通过数值、物理与视觉复审')
    if group=='thermal' and any(a.adp_flag!='I' for ph in p.phases() for a in ph.atoms()):errors.append('仅支持各向同性温度参数，不自动转换模型')
    return errors

def execute(folder,config,key=''):
    folder=Path(folder);state={'software_name':config.get('software_name',APP_NAME),'software_version':config.get('software_version',VERSION),'workflow':'single_anchor_auto_v3' if config.get('automatic',True) else 'single_anchor_visual_gate_v2','status':'running','phase':1,'history':[],
        'advice':[],'completed':[],'message':'阶段一：仅导入原始谱，不拟合',
        'implemented_stages':[1,2,5,6],'not_implemented_stages':[3,4],'quality':{'numerical_converged':False,'physical_checks_passed':False,'operator_accepted':False}}
    def emit():write_json(folder/'status.json',state)
    automatic=config.get('automatic',True)
    mode=config.get('refinement_mode','legacy')
    final_review=mode=='legacy' or bool(config.get('final_visual_review'))
    enhanced=automatic and bool(config.get('vlm_enhanced_review'))
    scope={'quantitative':'final' if final_review else 'off',
           'advanced':'advanced_and_final' if final_review else 'advanced'}.get(mode,'legacy')
    state.update(refinement_mode=mode,visual_review_scope=scope,vlm_enhanced_review=enhanced,phase_mapping=config.get('phase_mapping',{}))
    if automatic and not final_review:state['quality']['visual_review_status']='not_requested'
    state['automatic']=automatic;state['tolerant_mode']=bool(config.get('tolerant_mode',True))
    gate=(AutoGate if automatic else HumanGate)(folder,state,emit,key,config.get('model',''),config.get('vlm_endpoint',''))
    emit();p=None;accepted=None;raw_accepted=False
    try:
        files=[path for suffix in XRD_SUFFIXES if (path:=folder/('input'+suffix)).is_file()]
        if len(files)!=1:
            raise ValueError('请提供且只提供一个受支持的衍射谱文件')
        phase_files=ordered_cifs(folder)
        state['phase_count']=len(phase_files)
        source=files[0]
        a,state['input_diagnostics'],wave,excluded=read_diffraction(source,config.get('scan_number'))
        np.savetxt(folder/'normalized.xye',a)
        inst=folder/'instrument.instprm'
        profile=config.get('instrument_profile',{})
        instrument_warning=''
        try:
            wavelengths=wavelength_parameters(wave) if source.suffix=='.xrdml' else wave
        except ValueError as exc:
            if not inst.is_file():raise
            wavelengths={}
            instrument_warning='谱图波长记录无法核对：'+str(exc)
        if inst.is_file():
            instrument_hash=sha256(inst)
            if profile.get('sha256') and instrument_hash!=profile['sha256']:
                raise ValueError('运行目录的仪器文件与所选预设不一致，请重新导入或选择文件')
            instrument_info=inspect_instrument(inst)
            instrument_source='已保存预设' if profile.get('kind')=='preset' else '手选仪器文件'
            if not instrument_warning:
                instrument_warning=wavelength_warning(instrument_info['wavelengths'],wavelengths)
        else:
            if profile.get('kind') in {'file','preset'}:raise ValueError('运行目录缺少已选仪器文件')
            inst=folder/'default.instprm'
            default_instrument(inst,wavelengths)
            profile={}
            instrument_hash=sha256(inst)
            instrument_info=inspect_instrument(inst)
            instrument_source=state['input_diagnostics']['format']+' 波长 + 默认峰形' if wavelengths else '默认 Cu Kα 与峰形'
        state['input_diagnostics']['instrument_source']=instrument_source
        state['input_diagnostics']['instrument_profile']={**profile,**instrument_info,'sha256':instrument_hash,
                                                          'run_file':inst.name,'warning':instrument_warning}
        if instrument_warning:state['quality']['diagnostic_flags']=[instrument_warning]
        p=G2.G2Project(newgpx=str(folder/'imported.gpx'))
        h=p.add_powder_histogram(str(folder/'normalized.xye'),str(inst),fmthint='xye')
        if excluded is not None:
            h.data['data'][1][2][excluded]=0.
        if h.data['Instrument Parameters'][0]['Type'][0]!='PXC':raise ValueError('仅支持PXC粉末X射线')
        h.data['Sample Parameters']['Type']='Bragg-Brentano';h.data['Sample Parameters']['Scale']=[1.,False]
        for i,phase_file in enumerate(phase_files,1):
            name=f'Phase_{i}'
            try:
                ph=p.add_phase(str(phase_file),phasename=name,histograms=[h])
            except G2.G2ImportException as exc:
                label=state['phase_mapping'].get(name,phase_file.name)
                raise ValueError(f'物相 {i}（{label}）CIF 导入失败：{exc}') from exc
            ph.set_refinements({'Cell':False,'Atoms':{'all':''}});ph.set_HAP_refinements({'Scale':False})
        for value in h.data['Instrument Parameters'][0].values():
            if len(value)>2:value[2]=False
        h.set_refinements({'Background':{'type':'chebyschev-1','no. coeffs':6,'refine':False,'coeffs':[0.]*6}})
        p.save();initial_atoms=atomic_reference(p)
        cells={ph.name:list(ph.data['General']['Cell'][1:8]) for ph in p.phases()}
        raw=evidence_plot(p,folder,'raw',raw=True)
        action,proposal=gate.wait('raw_screen',raw,details='仅导入，无正向谱计算、无拟合。检查原始谱与CIF理论位置；理论位置不是观测峰索引。'+state['input_diagnostics']['warning'])
        if action!='accept':state.update(status='needs_review',message='原始图谱筛查未接受；没有进行任何拟合');return state
        state['background_degree']=6 if state['background_shape']=='flat' else 13
        state['background_degree_range']=[6,12] if state['background_shape']=='flat' else [13,20]
        append_log(folder,{'event':'background_policy','shape':state['background_shape'],'degree':state['background_degree'],'range':state['background_degree_range'],'coefficient_count':state['background_degree']+1})
        raw_accepted=True;state['phase']=2;state['message']='阶段二：锚点；通过GSAS-II建立保守初值';emit()
        # Forward calculation is only permitted AFTER explicit raw-screen approval.
        # No extra least-squares scale group is run before background.
        p.set_Controls('cycles',0);p.refine()
        h=p.histograms()[0];net=np.asarray(h.getdata('Ycalc'))-np.asarray(h.getdata('Background'))
        # Conservative configuration of a common initial scale through GSAS-II;
        # unlike the former initializer this does not solve an external LS problem.
        seed=.5*float(np.max(a[:,1]))/max(float(np.max(net)),1e-30)
        if not np.isfinite(seed) or not 0<seed<1e15:raise ValueError('无法建立保守尺度初值，请检查CIF、波长和测量范围')
        for ph in p.phases():ph.data['Histograms'][h.name]['Scale'][0]*=seed
        p.refine();p.set_Controls('cycles',config.get('cycles',20))
        p.set_Controls('parmMin',-.5,':0:Zero');p.set_Controls('parmMax',.5,':0:Zero')
        p.set_Controls('parmMin',1e-12,'*:0:Scale')
        state['initialization']={'method':'conservative common initial scale; native forward calculation only after operator raw approval','common_scale_seed':seed,'external_optimizer_used':False,'note':'Auto mode uses native background fixed-point fitting before zero/scale refinement.'}
        p.save(str(folder/'initial.gpx'));accepted=folder/'initial.gpx'
        groups=list(GROUPS)
        if automatic:groups.insert(groups.index('gaussian'),'gaussian_w')
        if config.get('try_lorentzian',True):groups.append('lorentzian')
        if automatic and (config.get('residual_repair',True) or enhanced):groups.append('residual_repair')
        if mode!='quantitative' and config.get('allow_coordinates',True):groups.append('coordinates')
        if mode!='quantitative' and config.get('allow_thermal',True):groups.append('thermal')
        group_index=0;rounds={}
        while group_index<len(groups):
            group=groups[group_index];rounds[group]=rounds.get(group,0)+1
            round_id=rounds[group]
            state['active_round']=round_id
            if (folder/'cancel.flag').exists():raise Cancelled()
            if group=='residual_repair':
                if all(g in state['completed'] for g in GROUPS):
                    from residual_repair import repair
                    p=repair(p,folder,config,state,emit,gate,cells,initial_atoms,structural_checks,evidence_plot)
                    accepted=folder/'accepted.gpx';state['completed'].append(group)
                else:
                    state['residual_repair']={'status':'skipped','reason':'基础组未全部通过，不能用修正循环替代失败的基础精修'}
                group_index+=1;emit();continue
            if group in ['lorentzian','coordinates','thermal']:
                imgs=evidence_plot(p,folder,'before_'+group)
                eligibility=structure_eligibility(p,group,state,cells,initial_atoms) if group in ['coordinates','thermal'] else []
                action,authorization=gate.wait('authorize_'+group,imgs,allow_accept=not eligibility,
                    details=('执行层前置检查：'+('; '.join(eligibility) if eligibility else '通过')+'。仅在视觉明确认为当前拟合基本合理时测试'+LABELS[group]+'；占位率固定。'),model_approval=group in ['coordinates','thermal'])
                if group in ['coordinates','thermal']:
                    state.setdefault('structure_gates',[]).append({'group':group,'round':round_id,'physical_and_prerequisite_errors':eligibility,'visual_gate':authorization['gate'],'visual_reason':authorization.get('reason',''),'source':authorization['source'],'residual_severity':authorization.get('residual_severity'),'structure_readiness':authorization.get('structure_readiness'),'tolerant_mode':state['tolerant_mode'],'warnings':['零点接近边界，宽松模式允许受控试探，仍需复核'] if abs(snapshot(p)['instrument']['Zero'])>.4 else [],'opened':action=='accept'})
                    emit()
                if action=='rollback':
                    state.setdefault('skipped_groups',[]).append(group);group_index+=1;continue
            checkpoint=folder/(group+f'_round{round_id}_before.gpx');p.save(str(checkpoint));p.save(str(folder/'working.gpx'))
            before=snapshot(p)['rwp'];failure=[];stable=0;last=None;converged=False
            state['message']='GSAS-II 正在精修：'+LABELS[group];emit()
            try:
                configure(p,group,state['background_degree'])
                if automatic and group=='coordinates' and round_id>1:
                    for site in state.get('coordinate_retry_fixed_atoms',[]):
                        atom=next(ph for ph in p.phases() if ph.name==site['phase']).atoms()[site['index']]
                        atom.refinement_flags=atom.refinement_flags.replace('X','')
                    if state.get('coordinate_retry_fixed_atoms'):
                        append_log(folder,{'event':'coordinate_retry_constraints','fixed_atoms':state['coordinate_retry_fixed_atoms'],'reason':'H/D sites escaped displacement guard in rejected candidate; restore checkpoint and hold these sites for retry'})
                if automatic and group=='background':
                    h=p.histograms()[0]
                    h.calc_autobkg()
                    h.fit_fixed_points()
                    h.set_refinements({'Background':False})
                    append_log(folder,{'event':'background_native_estimate','method':'GSAS-II calc_autobkg + fit_fixed_points','degree':state['background_degree'],'frozen_until_scale':True})
                if automatic and group=='scale' and round_id==1:p.histograms()[0].set_refinements({'Background':True})
                if automatic and group in ['gaussian','lorentzian']:
                    for ph in p.phases():ph.set_refinements({'Cell':False})
                    p.histograms()[0].set_refinements({'Background':False})
                    # Cell and broadening can compensate each other; keep the
                    # independently fitted cell while calibrating peak widths.
                    if round_id>1:
                        p.histograms()[0].clear_refinements({'Instrument Parameters':['U','V','X','Y']})
                        p.histograms()[0].set_refinements({'Instrument Parameters':['W'] if group!='lorentzian' else ['X']})
                if automatic and round_id>1:p.histograms()[0].set_refinements({'Background':False})
                for attempt in range(config.get('repeats',8)):
                    if (folder/'cancel.flag').exists():raise Cancelled()
                    if automatic and group=='background':
                        p.set_Controls('cycles',0);p.refine();p.set_Controls('cycles',config.get('cycles',20))
                    else:p.refine()
                    current=snapshot(p)
                    failure=validate(p,cells)+structural_checks(p,initial_atoms)
                    rel=None if last is None else abs(current['rwp']-last)/max(abs(last),1e-12)
                    if not (automatic and group=='background') and current['rwp']>before+max(1e-8,before*1e-4):failure.append('Rwp增大超过数值容差')
                    state['history'].append({'stage':group,'round':round_id,'background_degree':state['background_degree'],'attempt':attempt+1,'rwp':current['rwp'],'relative_change':rel,
                        'accepted':False,'numeric_checks_passed':not failure,'errors':failure,'active_refinements':current['active_refinements'],'fixed_hydrogen_retry':state.get('coordinate_retry_fixed_atoms',[]) if group in ['coordinates','thermal'] else [],'note':'自动候选检查中' if automatic else '仅为候选，待操作者确认'})
                    emit()
                    if failure:break
                    stable=stable+1 if rel is not None and rel<.01 else 0;last=current['rwp'];before=last
                    if stable>=2:converged=True;break
                if not converged and not failure:failure=['达到每组调用上限，未满足连续两次相对变化小于1%']
            except Cancelled:raise
            except Exception as exc:failure=[type(exc).__name__+': '+str(exc)]
            state['candidate']=snapshot(p)
            imgs=evidence_plot(p,folder,'candidate_'+group)
            p.save(str(folder/(group+f'_round{round_id}_candidate.gpx')))
            action,proposal=gate.wait('anchor_'+group,imgs,allow_accept=converged and not failure,
                details='组：'+LABELS[group]+'。数值检查：'+('通过；仍需审图确认' if not failure else '; '.join(failure)))
            if action=='rollback':
                if automatic and group=='coordinates' and round_id==1 and failure:
                    fixed=hydrogen_retry_atoms(p,initial_atoms)
                    if fixed:state['coordinate_retry_fixed_atoms']=fixed
                p=G2.G2Project(gpxfile=str(checkpoint));state.pop('candidate',None)
                state['current']=snapshot(p)
                if group=='background':state['background_degree']=min(state['background_degree']+2,state['background_degree_range'][1])
                reason='；'.join(failure) or proposal.get('reason') or '审查未接受该候选'
                state.setdefault('rollbacks',[]).append({'stage':group,'label':LABELS[group],'round':round_id,'reason':reason})
                append_log(folder,{'event':'rollback_executed','stage':group,'round':round_id,'checkpoint':checkpoint.name,'reason':reason,'next_background_degree':state['background_degree']})
                if automatic:
                    if round_id>=2:
                        state.setdefault('failed_groups',[]).append(group)
                        if group in ['background','zero','scale']:
                            state.update(status='needs_review',message='基础组两次失败，自动停止并保留有效检查点');break
                        group_index+=1
                    continue
                retry_images=evidence_plot(p,folder,'rollback_'+group)
                while True:
                    retry_action,_=gate.wait('retry_'+group,retry_images,details='已恢复本组前检查点。接受=重新尝试本组；回退/暂停=继续等待；停止=导出已接受结果。背景重试阶数：'+str(state['background_degree'])+'。其他组按相同配置重试，若仍失败请停止并检查模型。')
                    if retry_action=='accept':break
                continue
            if automatic and round_id>1 and group in ['gaussian','lorentzian']:state.setdefault('degraded_groups',[]).append(group)
            p.save(str(folder/'accepted.gpx'));accepted=folder/'accepted.gpx';state['completed'].append(group)
            state['current']=snapshot(p);state.pop('candidate',None)
            for row in state['history']:
                if row['stage']==group and row.get('round')==round_id:row['accepted']=True;row['note']='自动数值检查通过' if automatic else '本组经操作者确认接受'
            if proposal['morphology']=='sharp_fixed' and group in ['gaussian','lorentzian']:
                state['structure_warning']='VLM提示尖锐固定残差；后续坐标/热参数仍需单独模型可靠性确认。'
            group_index+=1
            emit()
        if state['status']=='running':state['status']='anchor_complete'
        if accepted and accepted.name=='accepted.gpx':
            state['phase']=5;p=G2.G2Project(gpxfile=str(accepted))
            final_errors=validate(p,cells)+structural_checks(p,initial_atoms)
            all_required=all(g in state['completed'] for g in GROUPS)
            diagnostic_flags=[instrument_warning] if instrument_warning else []
            if abs(snapshot(p)['instrument']['Zero'])>.4:diagnostic_flags.append('零点接近±0.5°边界，可能存在峰位/晶胞/峰形补偿；需复核仪器与初值')
            state['quality']['diagnostic_flags']=diagnostic_flags
            state['quality'].update(numerical_converged=all_required,physical_checks_passed=not final_errors,physical_errors=final_errors,exploratory_structure_stages=state.get('exploratory_structure_stages',[]),parameter_strategy_degraded=bool(state.get('degraded_groups')),failed_groups=state.get('failed_groups',[]))
            if all_required:
                review_needed=bool(final_errors or diagnostic_flags or state.get('failed_groups') or state.get('exploratory_structure_stages') or state.get('degraded_groups'))
                if automatic and not final_review:
                    state.update(status='needs_review' if review_needed else 'complete',
                                 message='基础精修完成，保留模型需复核。' if review_needed else '基础精修完成。')
                    return state
                imgs=evidence_plot(p,folder,'final')
                final_action,final_proposal=gate.wait('final_review',imgs,allow_accept=not final_errors and not diagnostic_flags,
                    details='单谱终检。未实现序列演化审查。只有数值及物理检查通过时才允许最终接受；Rwp合理性由操作者结合数据判断。')
                state['quality']['visual_verdict']=final_proposal['suspicion'] if final_proposal['source']=='vlm' else 'unavailable'
                state['quality']['operator_accepted']=False if automatic else final_action=='accept'
                state['quality']['automatic_visual_acceptance']=automatic and final_action=='accept'
                if automatic:
                    state['quality']['visual_review_status']=('passed' if final_proposal['visual_passed'] else 'review_required') if final_proposal['source']=='vlm' else 'unavailable'
                status='complete' if final_action=='accept' and not (automatic and review_needed) else 'needs_review'
                message=('基础精修完成，最终审图通过。' if automatic else '单谱锚点经操作者最终接受。') if status=='complete' else '计算完成，保留模型待复核。'
                state.update(status=status,message=message)
            else:
                state['quality']['visual_verdict']='not_reviewed_incomplete_anchor'
                if final_review:state['quality']['visual_review_status']='not_reviewed_incomplete_anchor'
                state.update(status='needs_review',message='已回退；基础组未全部接受，导出部分结果，不申请整体接受。')
    except Cancelled:
        state.update(status='cancelled',message='已停止，保留最后通过检查的项目。')
    except Exception as exc:
        traceback.print_exc();state.update(status='failed',message=type(exc).__name__+': '+str(exc))
    finally:
        state.pop('gate',None);(folder/'gate_request.json').unlink(missing_ok=True)
        state.pop('candidate',None)
        if (folder/'accepted.gpx').exists():
            p=G2.G2Project(gpxfile=str(folder/'accepted.gpx'));state['current']=snapshot(p)
            evidence_plot(p,folder,'delivered')
            h=p.histograms()[0]
            np.savetxt(folder/'curves.csv',np.column_stack([h.getdata(k) for k in ['X','Yobs','Ycalc','Background','Residual']]),delimiter=',',header='two_theta,observed,calculated,background,residual',comments='')
            if 'scale' in state['completed']:
                phases=p.phases()
                # GSAS-II omits single-phase fractions. Normalization to its
                # only modeled phase is exact, with no estimated uncertainty.
                state['mass_fractions']={phases[0].name:(1.,None)} if len(phases)==1 else h.ComputeMassFracs()
        if automatic:state['calculation_finished']=True
        state['phase']=6;state['quantification_note']='质量分数在输入晶相之间归一化。人工接受与数值收敛均不能证明物相/定量无误。阶段三、四未实现。'
        emit()
    return state
