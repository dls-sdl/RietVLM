"""Bounded native peak diagnostics and transactional residual correction.

No nominal composition or VLM-generated numerical value enters a solver.
Local peak fits live in separate GPX files and never replace a Rietveld model.
"""
import copy
import uuid
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from engine import G2, snapshot, validate, write_json
from visual_gate import Cancelled, append_log, digest
from GSASII import GSASIIpwd as pwd


def freeze(p):
    h=p.histograms()[0]
    h.set_refinements({'Background':False})
    for value in h.data['Instrument Parameters'][0].values():
        if len(value)>2:value[2]=False
    for value in h.data['Sample Parameters'].values():
        if isinstance(value,list) and len(value)==2 and isinstance(value[1],bool):value[1]=False
    for ph in p.phases():
        ph.set_refinements({'Cell':False,'Atoms':{'all':''}})
        ph.set_HAP_refinements({'Scale':True})


def candidates(p):
    """Use GSAS-II/CIF reflection positions, never visual angle reading."""
    h=p.histograms()[0];ip=h.data['Instrument Parameters'][0]
    x=np.asarray(h.getdata('X'));rows=[]
    for phase,entry in h.data['Reflection Lists'].items():
        for r in entry['RefList']:
            if len(r)>11 and np.isfinite(r[5]) and r[9]*r[11]>0:
                rows.append({'phase':phase,'position':float(r[5]),'strength':float(r[9]*r[11])})
    if not rows:return []
    threshold=max(r['strength'] for r in rows)*.03
    strong=sorted([r for r in rows if r['strength']>=threshold],key=lambda r:r['position'])
    selected=[]
    for i,row in enumerate(strong):
        pos=row['position'];width=float(pwd.getFWHM(pos,ip))
        # These reflections are angle-sorted, so the nearest overlap is
        # adjacent even when several phases share the same peak position.
        left=pos-strong[i-1]['position'] if i>0 else float('inf')
        right=strong[i+1]['position']-pos if i+1<len(strong) else float('inf')
        separation=min(left,right) if len(strong)>1 else 2.
        half=min(.9,separation*.4)
        if not np.isfinite(width) or width<=0 or half<max(.18,1.5*width):continue
        if pos-half<=x.min() or pos+half>=x.max():continue
        if np.count_nonzero((x>=pos-half)&(x<=pos+half))<15:continue
        selected.append({**row,'half_window':half,'predicted_fwhm':width})
    # At most four separated windows, sorted by native calculated strength.
    return sorted(selected,key=lambda r:r['strength'],reverse=True)[:4]


def local_evidence(folder,p,low,high,label,valid=True):
    h=p.histograms()[0];x=np.asarray(h.getdata('X'));mask=(x>=low)&(x<=high)
    obs=np.asarray(h.getdata('Yobs'))[mask];calc=np.asarray(h.getdata('Ycalc'))[mask]
    fig,axes=plt.subplots(2,1,figsize=(9,5),sharex=True,gridspec_kw={'height_ratios':[3,1]})
    axes[0].plot(x[mask],obs,label='Observed');axes[0].plot(x[mask],calc,label='Native local peak fit')
    axes[0].legend();axes[0].set_title('Independent local diagnostic; NOT a phase-fraction fit' if valid else 'Unreliable local diagnostic: rejected by native checks; NOT a phase-fraction fit')
    axes[1].plot(x[mask],obs-calc);axes[1].axhline(0,color='gray',lw=.5)
    axes[1].set_xlabel('2 theta (degree)');axes[1].set_ylabel('Observed - calculated')
    ident=label+'_'+uuid.uuid4().hex[:10];dest=folder/'evidence';dest.mkdir(exist_ok=True)
    fig.tight_layout();operator=dest/(ident+'_operator.png');fig.savefig(operator,dpi=120)
    for ax in axes:ax.set_xticks([]);ax.set_yticks([])
    axes[1].set_xlabel('Low-angle side                         High-angle side')
    blind=dest/(ident+'_vlm.png');fig.tight_layout();fig.savefig(blind,dpi=120);plt.close(fig)
    entry={'id':ident,'operator_path':str(operator.relative_to(folder)),'vlm_path':str(blind.relative_to(folder)),
           'sha256':digest(blind),'operator_sha256':digest(operator),'kind':'independent_native_local_peak_fit'}
    append_log(folder,{'event':'evidence_created',**entry})
    return entry


def diagnose(p,folder,state,emit):
    folder=Path(folder);dest=folder/'peak_diagnostics';dest.mkdir(exist_ok=True)
    source=dest/'source.gpx';p.save(str(source))
    selected=candidates(p);records=[];images=[]
    for index,item in enumerate(selected):
        if (folder/'cancel.flag').exists():raise Cancelled()
        state['message']='GSAS-II 局部峰诊断：'+str(index+1);emit()
        q=G2.G2Project(gpxfile=str(source));q.save(str(dest/f'peak_{index+1}.gpx'));freeze(q)
        h=q.histograms()[0];pos=item['position'];half=item['half_window']
        h.Limits('lower',pos-half);h.Limits('upper',pos+half)
        h.data['Peak List']['peaks']=[]
        x=np.asarray(h.getdata('X'));y=np.asarray(h.getdata('Yobs'));bg=np.asarray(h.getdata('Background'))
        mask=(x>=pos-half)&(x<=pos+half)
        area=max(float(np.trapezoid(np.maximum(y[mask]-bg[mask],0),x[mask]))*100,1e-8)
        edges=np.r_[y[mask][:3],y[mask][-3:]]
        h.set_refinements({'Background':{'type':'chebyschev-1','no. coeffs':2,'coeffs':[float(np.median(edges)),0.],'refine':True}})
        record={**item,'file':str((dest/f'peak_{index+1}.gpx').relative_to(folder))}
        try:
            h.add_peak(area=area,ttheta=pos)
            h.set_peakFlags(area=True,pos=False,sig=False,gam=False);h.refine_peaks()
            h.set_peakFlags(area=True,pos=True,sig=True,gam=True);result=h.refine_peaks(mode='hold')
            fit=h.PeakList[0];center,intensity,sig,gam=map(float,fit)
            errors=[]
            local_rwp=float(result[3].get('Rwp',float('inf')))
            if not np.isfinite(local_rwp) or local_rwp>20:errors.append('局部Rwp超过保守20%诊断阈值，疑似重叠或峰形不适用')
            for field in ['Background','Ycalc']:
                values=np.asarray(h.getdata(field))[mask]
                if not np.isfinite(values).all() or values.min()<-1e-6:errors.append('局部'+field+'出现非有限或负强度')
            if result[7]:errors.append('局部峰拟合存在奇异/不可辨识参数')
            if not np.isfinite(fit).all() or intensity<=0 or sig<=0 or gam<0:errors.append('非物理局部峰参数')
            if abs(center-pos)>half*.8:errors.append('峰心偏离诊断窗口')
            fwhm=float(pwd.getgamFW(gam,np.sqrt(max(sig,0))))/100
            if not 0<fwhm<half:errors.append('局部峰过宽，可能重叠或不适用')
            record.update(accepted=not errors,errors=errors,local_rwp=local_rwp,fitted_position=center,position_difference=center-pos,
                fitted_fwhm=fwhm,width_ratio=fwhm/item['predicted_fwhm'],position_esd=float(result[0].get('pos0',0)))
            q.save();images.append(local_evidence(folder,q,pos-half,pos+half,'local_peak',valid=not errors))
        except Exception as exc:
            record.update(accepted=False,errors=[type(exc).__name__+': '+str(exc)])
        pwd.setPeakInstPrmMode(True)
        records.append(record)
    summary={'source':'GSAS-II CIF reflection positions + independent native peak fits','selected':len(selected),'isolation_threshold_relative_intensity':.03,'minimum_half_window_fwhm_ratio':1.5,'local_rwp_limit':20,'peaks':records,
             'note':'Isolation is screened against stronger calculated reflections; weak/unknown overlaps can remain. No new HKL assignment. Local peak fits do not alter the Rietveld model.'}
    write_json(folder/'peak_diagnostics.json',summary)
    append_log(folder,{'event':'native_peak_diagnostics',**summary,'evidence':images})
    # Restore the caller's filename, not its numerical state, after diagnostic save.
    p.save(str(folder/'accepted.gpx'))
    return summary,images


def setup_trial(p,kind,zero_reference):
    freeze(p);h=p.histograms()[0]
    if kind=='zero':h.set_refinements({'Instrument Parameters':['Zero']})
    elif kind=='sample_shift':
        h.data['Instrument Parameters'][0]['Zero'][1]=zero_reference
        h.set_refinements({'Sample Parameters':['Shift']})
        p.set_Controls('parmMin',-500.,':0:Shift');p.set_Controls('parmMax',500.,':0:Shift')
    elif kind in ['cell','cell_recheck']:
        for ph in p.phases():ph.set_refinements({'Cell':True})
    elif kind=='width':h.set_refinements({'Instrument Parameters':['W','X','Y']})
    elif kind=='asymmetry':
        h.set_refinements({'Instrument Parameters':['SH/L']})
        p.set_Controls('parmMin',.0001,':0:SH/L');p.set_Controls('parmMax',.1,':0:SH/L')
    elif kind=='background_scale':h.set_refinements({'Background':True})
    else:raise ValueError('Unknown residual repair trial')


def guided_trials(opinion,position_issue,width_issue):
    if opinion.get('source')!='vlm' or opinion.get('morphology') in {'random_noise','unclear'}:
        return []
    suggestions={
        'check_background':['background_scale'],
        'check_profile':['width','asymmetry'],
        'evaluate_high_angle':['cell_recheck','width'],
    }
    suggestion=opinion.get('suggestion')
    if suggestion=='inspect_single_peak':
        if position_issue:return ['zero','sample_shift']
        if width_issue:return ['width','asymmetry']
    return suggestions.get(suggestion,[])


def repair(p,folder,config,state,emit,gate,cells,initial_atoms,structure_check,evidence_plot):
    folder=Path(folder);dest=folder/'residual_repair';dest.mkdir(exist_ok=True)
    baseline=snapshot(p)['rwp'];p.save(str(folder/'accepted.gpx'))
    enhanced=bool(state.get('vlm_enhanced_review'))
    record={'status':'running','baseline_rwp':baseline,'trials':[],
            'max_passes':2 if enhanced else min(2,max(1,int(config.get('repair_passes',1))))}
    state['residual_repair']=record;emit()
    diagnostics,local_images=diagnose(p,folder,state,emit)
    initial_images=evidence_plot(p,folder,'repair_before')
    _,opinion=gate.wait('repair_review_before',initial_images+local_images,details='完整Rietveld图与独立局部峰诊断。局部拟合不是相定量，不作新峰索引。仅判断峰位、峰宽、不对称与背景形态。')
    usable=[v for v in diagnostics['peaks'] if v.get('accepted')]
    position_issue=any(abs(v['position_difference'])>max(.005,3*v['position_esd']) for v in usable)
    width_issue=any(not .8<v['width_ratio']<1.25 for v in usable)
    targeted=guided_trials(opinion,position_issue,width_issue) if enhanced else []
    systematic=opinion.get('morphology') in {'sharp_fixed','broad_systematic','mixed'} and not targeted
    # Without trustworthy local fits, bounded correction trials remain hypotheses.
    exploratory=not usable and opinion.get('morphology')!='random_noise' and not targeted
    plan=[]
    if position_issue or systematic or exploratory:plan+=['zero','sample_shift','cell']
    if width_issue or systematic or exploratory:plan+=['width','asymmetry']
    if plan and not targeted:plan+=['cell_recheck','background_scale']
    plan=list(dict.fromkeys(plan+targeted))
    offsets=[v['position_difference'] for v in usable if abs(v['position_difference'])>max(.005,3*v['position_esd'])]
    position_pattern='mixed_sign_offsets; angle or phase dependence requires review' if offsets and min(offsets)<0<max(offsets) else ('same_sign_offsets; not sufficient to identify a unique cause' if offsets else 'no significant isolated-peak offset detected')
    record.update(position_issue=position_issue,width_issue=width_issue,position_pattern=position_pattern,diagnostic_usable_peaks=len(usable),plan=plan,zero_reference='imported instrument value; alternative displacement hypothesis, not a calibration')
    imported=G2.G2Project(gpxfile=str(folder/'imported.gpx'))
    zero_reference=float(imported.histograms()[0].data['Instrument Parameters'][0]['Zero'][1])
    first_review_images=None
    review=None
    for pass_index in range(record['max_passes']):
        changed=False
        # Zero and Shift must be compared against the SAME saved baseline.
        position_base=dest/f'pass_{pass_index+1}_position_base.gpx';p.save(str(position_base))
        for kind in plan:
            if (folder/'cancel.flag').exists():raise Cancelled()
            checkpoint=dest/f'pass_{pass_index+1}_{kind}_before.gpx';p.save(str(checkpoint))
            source=position_base if kind in ['zero','sample_shift'] else checkpoint
            q=G2.G2Project(gpxfile=str(source));q.save(str(dest/f'pass_{pass_index+1}_{kind}_candidate.gpx'))
            before=snapshot(p)['rwp'];row={'pass':pass_index+1,'kind':kind,'before_rwp':before,'accepted':False,'history':[]}
            state['message']='残差修正：'+kind+'（独立检查点试验）';emit()
            errors=[];stable=0;last=None;converged=False
            try:
                setup_trial(q,kind,zero_reference);q.set_Controls('cycles',config.get('cycles',20))
                for iteration in range(min(8,max(3,int(config.get('repeats',8))))):
                    if (folder/'cancel.flag').exists():raise Cancelled()
                    q.refine();current=snapshot(q);errors=validate(q,cells)+structure_check(q,initial_atoms)
                    shift=q.histograms()[0].data['Sample Parameters'].get('Shift',[0])[0]
                    if not np.isfinite(shift) or abs(shift)>500:errors.append('样品位移超出±500µm边界')
                    rel=None if last is None else abs(current['rwp']-last)/max(abs(last),1e-12)
                    row['history'].append({'iteration':iteration+1,'rwp':current['rwp'],'relative_change':rel,'errors':list(errors)})
                    if errors:break
                    if last is not None and current['rwp']>last+max(1e-8,last*1e-4):errors.append('候选Rwp数值发散');break
                    stable=stable+1 if rel is not None and rel<.01 else 0;last=current['rwp']
                    if stable>=2:converged=True;break
                if not converged and not errors:errors=['候选未满足连续两次相对变化小于1%']
                row['after_rwp']=snapshot(q)['rwp']
                if not errors and row['after_rwp']<before-max(1e-6,before*1e-4):
                    p=q;p.save(str(folder/'accepted.gpx'));row['accepted']=True;changed=True
                    state['current']=snapshot(p)
                elif not errors:errors=['未优于当前保留模型，不采用']
            except Cancelled:raise
            except Exception as exc:errors=[type(exc).__name__+': '+str(exc)]
            row['errors']=errors
            if not row['accepted']:
                p=G2.G2Project(gpxfile=str(checkpoint))
                append_log(folder,{'event':'repair_rollback','kind':kind,'checkpoint':str(checkpoint.relative_to(folder)),'errors':errors})
            row['evidence']=evidence_plot(q if row.get('after_rwp') is not None else p,folder,'repair_'+kind)
            record['trials'].append(row);append_log(folder,{'event':'repair_trial',**row});emit()
        if enhanced and pass_index==0:
            first_review_images=evidence_plot(p,folder,'repair_pass1')
            _,review=gate.wait('repair_review_after',first_review_images,
                               details='首轮修正后，请指出剩余最值得复试的一类残差。')
            previous=set(plan)
            plan=guided_trials(review,position_issue,width_issue)
            if not changed:plan=[kind for kind in plan if kind not in previous]
            if not plan:break
            record['guided_pass']={'suggestion':review['suggestion'],'plan':plan,'baseline_rwp':snapshot(p)['rwp']}
            emit()
        elif not changed:break
    p.save(str(folder/'accepted.gpx'))
    if 'guided_pass' in record:
        images=evidence_plot(p,folder,'repair_after')
        _,review=gate.wait('repair_review_final',first_review_images+images,
                           details='按顺序比较增强复试前后拟合，记录尚未解决的残差。')
        record['guided_pass']['final_rwp']=snapshot(p)['rwp']
    elif review is None:
        images=evidence_plot(p,folder,'repair_after')
        _,review=gate.wait('repair_review_after',images,details='受控修正后的完整Rietveld拟合；仍有系统残差则暂缓原子参数。不得因Rwp下降就认为定量正确。')
    record.update(status='finished',final_rwp=snapshot(p)['rwp'],review_gate=review['gate'],review_source=review['source'],review_reason=review['reason'])
    state['current']=snapshot(p)
    write_json(folder/'residual_repair.json',record);append_log(folder,{'event':'repair_completed',**record});emit()
    return p
