"""Export the accepted GPX, including fixed and constrained parameters."""
import csv,json,html,math
from pathlib import Path
import numpy as np
from app_info import APP_NAME
from result_assessment import MODE_LABELS,assessment
from publication_exports import export_publication
from structure_layout import structure_report
from structure_results import collect_structures

def plain(v):
    if isinstance(v,dict):return {str(k):plain(x) for k,x in v.items()}
    if isinstance(v,(list,tuple,np.ndarray)):return [plain(x) for x in v]
    if isinstance(v,(np.integer,)):return int(v)
    if isinstance(v,(float,np.floating)):return float(v) if math.isfinite(v) else None
    if isinstance(v,(str,int,bool)) or v is None:return v
    return str(v)

def export_report(folder):
    from engine import G2
    folder=Path(folder)
    status=json.loads((folder/'status.json').read_text(encoding='utf-8'))
    config=json.loads((folder/'config.json').read_text(encoding='utf-8')) if (folder/'config.json').exists() else {}
    rows=[];tree={};project=None
    project_path=folder/'accepted.gpx'
    if not project_path.exists() and (folder/'imported.gpx').exists():project_path=folder/'imported.gpx'
    def add(category,name,value,flag='',esd=None,unit='GSAS-II native'):
        rows.append({'category':category,'parameter':name,'value':plain(value),'refinement':flag,'standard_uncertainty':plain(esd),'unit':unit})
    if project_path.exists():
        project=G2.G2Project(gpxfile=str(project_path))
        project.data.setdefault('Covariance',{}).setdefault('data',{})
        if 'parmDict' not in project.data['Covariance']['data']:
            # Some GSAS-II builds do not persist parmDict in the GPX. Rebuild
            # it using the same native readers as Refine, without running a fit.
            from GSASII import GSASIIstrIO as io
            path=str(project_path)
            hist,phases=io.GetUsedHistogramsAndPhases(path)
            rb=io.GetRigidBodies(path)
            _,rb_params=io.GetRigidBodyModels(rb,Print=False)
            phase_data=io.GetPhaseData(phases,{},rb.get('RBIds',{'Vector':[],'Residue':[]}),Print=False)
            controls=dict(io.GetControls(path))
            for key,value in zip(['Natoms','atomIndx'],phase_data[:2]):controls[key]=value
            for key,value in zip(['FFtables','EFtables','ORBtables','BLtables','MFtables','maxSSwave'],phase_data[5:]):controls[key]=value
            _,hap,extra=io.GetHistogramPhaseData(phases,hist,Controls=controls,Print=False,resetRefList=False)
            controls.update(extra)
            _,hist_params,_,_=io.GetHistogramData(hist,Print=False)
            project.data['Covariance']['data']['parmDict']={**rb_params,**phase_data[3],**hap,**hist_params}
        varied=set(project.get_VaryList() or [])
        cov=project.data['Covariance']['data']
        varylist=cov.get('varyList',[])
        matrix=np.asarray(cov.get('covMatrix',[]))
        for name in sorted(project.get_ParmList() or []):
            value=cov['parmDict'][name];esd=None
            if name in varylist and matrix.ndim==2:
                index=varylist.index(name)
                if matrix[index,index]>=0:esd=float(np.sqrt(matrix[index,index]))
            add('native',name,value,'independent refined' if name in varied else 'fixed or constrained/derived',esd)
        for h in project.histograms():
            tree[h.name]={k:plain(v) for k,v in h.data.items() if k not in ['data','Reflection Lists']}
            for name,v in h.data['Instrument Parameters'][0].items():
                add('instrument',name,v[1],str(bool(v[2])) if len(v)>2 else 'fixed')
            for name,v in h.data['Sample Parameters'].items():
                add('sample',name,v[0] if isinstance(v,list) and len(v)==2 and isinstance(v[1],bool) else v,
                    str(v[1]) if isinstance(v,list) and len(v)==2 and isinstance(v[1],bool) else 'setting')
            bg=h.data['Background'][0]
            for i,v in enumerate(bg[3:]):add('background',f'coefficient_{i}',v,str(bg[1]))
        for ph in project.phases():
            tree[ph.name]=plain({k:v for k,v in ph.data.items() if k not in ['Drawing','RBModels']})
            for i,name in enumerate(['a','b','c','alpha','beta','gamma','volume']):
                add(ph.name+'/cell',name,ph.data['General']['Cell'][i+1],str(ph.data['General']['Cell'][0]),unit='angstrom' if i<3 else ('degree' if i<6 else 'angstrom^3'))
            for atom in ph.atoms():
                for name,v in zip(['x','y','z'],atom.coordinates):add(ph.name+'/'+atom.label,name,v,'X' in atom.refinement_flags,unit='fractional')
                add(ph.name+'/'+atom.label,'occupancy',atom.occupancy,'F' in atom.refinement_flags,unit='fraction')
                add(ph.name+'/'+atom.label,'ADP',atom.ADP,'U' in atom.refinement_flags,unit='angstrom^2')
            for hname,values in ph.data['Histograms'].items():
                for name,value in values.items():add(ph.name+'/HAP',name,value,'see native/flags')
        tree['Controls']=plain(project.data['Controls']['data'])
        tree['Constraints']=plain(project.data.get('Constraints',{}))
    with (folder/'final_parameters.csv').open('w',encoding='utf-8-sig',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=['category','parameter','value','refinement','standard_uncertainty','unit'])
        writer.writeheader()
        for row in rows:
            out=dict(row)
            if isinstance(out['value'],(dict,list)):out['value']=json.dumps(out['value'],ensure_ascii=False)
            writer.writerow(out)
    native_stats=plain(project.data.get('Covariance',{}).get('data',{}).get('Rvals',{})) if project else {}
    result=assessment(status)
    fractions=status.get('mass_fractions',{})
    mapping=status.get('phase_mapping') or config.get('phase_mapping',{})
    refined=project is not None and project_path.name=='accepted.gpx'
    structures=collect_structures(project,folder,status,mapping) if project else []
    if project:
        export_publication(folder,project,structures,native_stats,status,refined)
    (folder/'structure_results.json').write_text(
        json.dumps(plain({'source_project':project_path.name if project else None,'refined':refined,
                          'independent_parameters':native_stats.get('Nvars'),'phases':structures}),ensure_ascii=False,indent=2),
        encoding='utf-8')
    structure_html,structure_md=structure_report(structures,native_stats,refined,folder)
    phase_count=status.get('phase_count',len(project.phases()) if project else len(mapping))
    payload={'native_refinement_statistics':native_stats,'accepted_project':str(project_path) if project else None,'is_operator_accepted_model':project_path.name=='accepted.gpx' and not status.get('automatic',False),'parameters':rows,'project_parameter_tree':tree,
             'refinement_mode':status.get('refinement_mode',config.get('refinement_mode','legacy')),
             'result_assessment':result,'quality':status.get('quality',{}),'rollbacks':status.get('rollbacks',[]),
             'phase_count':phase_count,'phase_mapping':mapping,'mass_fractions':fractions,
             'software_name':status.get('software_name',config.get('software_name')),
             'software_version':status.get('software_version',config.get('software_version')),
             'instrument':status.get('input_diagnostics',{}).get('instrument_profile',{}),
             'note':'Native parameters include all get_ParmList entries. Missing uncertainty is not zero. Non-independent native variables may be fixed, constrained or derived. Readable phase/sample/HAP values include fixed settings.'}
    (folder/'final_parameters.json').write_text(json.dumps(plain(payload),ensure_ascii=False,indent=2),encoding='utf-8')
    nominal=config.get('nominal_mass_fractions')
    def mass_line(name,entry):
        value,uncertainty=entry
        wt=f'{value*100:.4f} wt.%' if value is not None else '不可用'
        esd=f'{uncertainty*100:.4f} 个百分点' if uncertainty is not None else '未提供'
        return f'- {mapping.get(name,name)}：{wt}，模型内标准不确定度 {esd}'
    masslines='\n'.join(mass_line(name,v) for name,v in fractions.items()) or '无可报告的质量分数。'
    if isinstance(nominal,list):
        nominal={f'Phase_{i}':value for i,value in enumerate(nominal,1)}
    comparisons=[]
    if nominal:
        for name,value in nominal.items():
            fitted=fractions.get(name,[None])[0]
            comparisons.append({'phase':name,'cif':mapping.get(name,name),'nominal_wt_percent':100*value,'refined_wt_percent':100*fitted if fitted is not None else None,'difference_percentage_points':100*(fitted-value) if fitted is not None else None})
    (folder/'composition_comparison.json').write_text(json.dumps(comparisons,ensure_ascii=False,indent=2),encoding='utf-8')
    with (folder/'composition_comparison.csv').open('w',encoding='utf-8-sig',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=['phase','cif','nominal_wt_percent','refined_wt_percent','difference_percentage_points']);writer.writeheader();writer.writerows(comparisons)
    comparison_text=json.dumps(comparisons,ensure_ascii=False,indent=2) if nominal else '未提供标称比例；只输出精修值。'
    stage_rows='\n'.join(f"| {r.get('stage')} | {r.get('attempt')} | {r.get('rwp')} | {r.get('relative_change')} | {r.get('accepted')} | {r.get('errors')} |" for r in status.get('history',[]))
    mode=MODE_LABELS.get(payload['refinement_mode'],payload['refinement_mode'])
    review_lines='\n'.join(line for line in [result['rollback'],*result['review_items']] if line)
    report=f'''# {APP_NAME} 单谱精修报告

运行软件：{status.get('software_name','GSAS-II 桌面版')} {status.get('software_version','版本未记录')}。精修模式：{mode}。输入物相数：{phase_count}。

状态：{status.get('status')}。{status.get('message','')}

数值状态：{result['numerical']}。物理检查：{result['physical']}。最终审图：{result['visual']}。
{review_lines}

最终保留模型 Rwp：{status.get('current',{}).get('rwp','不可用')} %。

{result['mass_label']}
{masslines}

{structure_md}

GSAS-II 原生精修统计量（chisq为加权残差平方和，GOF为引擎给出的拟合优度）：
{json.dumps(native_stats,ensure_ascii=False,indent=2)}

标称质量比验证（仅比较，不参与优化；偏差单位为百分点）：
{comparison_text}

输入与配置：
```json
{json.dumps(config,ensure_ascii=False,indent=2)}
```

输入权重与初始化诊断：
```json
{json.dumps({'input':status.get('input_diagnostics',{}),'initialization':status.get('initialization',{}),'background_restarts':status.get('background_restarts',[]),'background_shape':status.get('background_shape'),'background_degree':status.get('background_degree'),'background_classification_source':status.get('background_classification_source'),'degraded_groups':status.get('degraded_groups',[])},ensure_ascii=False,indent=2)}
```

## 参数与输出

最终参数表共 {len(rows)} 条（含原生参数及便于阅读的重复汇总）。以 accepted.gpx 为准，不导出被回退候选作为最终结果。
final_parameters.csv 可由 Excel 打开；final_parameters.json 包含完整原生参数表，以及晶胞、原子、相-直方图、仪器、样品、背景、Controls 和 Constraints 的参数树。
独立精修变量提供 GSAS-II 标准不确定度；空值表示接口未提供，不是零。原生非独立变量可能为固定、约束关联或派生量。

占位率保持固定。当前工作流：{status.get('workflow',config.get('workflow','legacy'))}。
单谱顺序：原始谱筛查→背景→零点→比例因子→晶胞→Gaussian U/V/W→按需Lorentzian X/Y→局部残差诊断及受控修正→确认模型可靠后才允许坐标/共享Uiso。默认每次20个内部循环，同组连续两次Rwp相对变化<1%且物理检查通过，才可保留候选。自动模式无需逐步人工确认；每组最多两轮，失败恢复检查点，基础组失败停止，其他组可保守跳过。人工模式保留逐组确认。背景按原始图平整度选择6–12阶或13–20阶（系数个数=阶数+1），初始取下限，回退重试升2阶至上限；具体选择及各轮记录见决策日志。序列阶段三、四未实现；单谱不评价序列演化平滑性。

参数来源文件：{project_path.name if project else '无'}。若为imported.gpx，表中仅为导入初值，不是精修成功结果。

残差诊断与受控修正（局部诊断数值仅来自引擎，不发送给VLM）：
```json
{json.dumps(status.get('residual_repair',{}),ensure_ascii=False,indent=2)}
```
独立局部峰诊断见 peak_diagnostics.json 与 peak_diagnostics/；每个候选检查点见 residual_repair/。

坐标重试策略涉及的失控氢原子（实际执行见coordinate_retry_constraints日志）：
{json.dumps(status.get('coordinate_retry_fixed_atoms',[]),ensure_ascii=False,indent=2)}

结构参数逐级放行记录：
```json
{json.dumps(status.get('structure_gates',[]),ensure_ascii=False,indent=2)}
```

独立质量标记（数值/物理/人工接受）：
```json
{json.dumps(status.get('quality',{}),ensure_ascii=False,indent=2)}
```

数值收敛不代表物相正确或定量准确。质量分数在输入晶相之间归一化，计算范围为所提供 CIF 对应的晶相。模型内标准不确定度未涵盖仪器、样品制备和模型的系统误差。仪器参数来源见输入诊断；默认峰形用于初始化。

## 参数组记录
| 组 | 调用 | Rwp/% | 相对变化 | 本次检查通过 | 错误 |
|---|---|---|---|---|---|
{stage_rows}

执行回退记录：
```json
{json.dumps(status.get('rollbacks',[]),ensure_ascii=False,indent=2)}
```

扩展组最终接受/回退：
```json
{json.dumps(status.get('extension_groups',[]),ensure_ascii=False,indent=2)}
```

## 专家意见（模型建议，不是已证实的物理结论）
```json
{json.dumps(status.get('advice',[]),ensure_ascii=False,indent=2)}
```
'''
    (folder/'report.md').write_text(report,encoding='utf-8')
    parameter_html=''.join('<tr>'+''.join('<td>'+html.escape(str(r[k]))+'</td>' for k in ['category','parameter','value','refinement','standard_uncertainty','unit'])+'</tr>' for r in rows)
    rwp=status.get('current',{}).get('rwp')
    rwp_label=f'{rwp:.4f}%' if isinstance(rwp,(int,float)) else '—'
    escape=html.escape
    quality_text=' · '.join((result['numerical'],'物理检查 '+result['physical'],'最终审图 '+result['visual']))
    page=f'''<!doctype html>
<html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>{APP_NAME} 精修报告</title>
<style>
body {{font:16px/1.6 "Segoe UI","Microsoft YaHei",sans-serif; margin:0; color:#19253a; background:#fff}}
header {{border-bottom:1px solid #dce3ed}}
header div,main {{max-width:1080px; margin:auto; padding:20px clamp(16px,4vw,42px)}}
header div {{display:flex; align-items:center; justify-content:space-between; gap:12px; flex-wrap:wrap}}
header strong {{font-size:22px}}
nav {{display:flex; gap:16px; flex-wrap:wrap}}
a {{color:#2458be}}
h1 {{font-size:30px; margin:4px 0 14px}}
h2 {{font-size:20px; margin:0 0 10px}}
section,details {{margin:0 0 18px; border:1px solid #dce3ed; border-radius:8px; padding:16px 20px}}
section p {{margin:5px 0}}
.rwp {{color:#2458be; font-size:26px; font-weight:bold; margin-right:14px}}
.caption {{color:#4b5d73}}
.scroll {{overflow:auto}}
table {{width:100%; border-collapse:collapse; font-size:14px}}
td,th {{text-align:left; border-bottom:1px solid #dce3ed; padding:8px; overflow-wrap:anywhere}}
th {{background:#f5f7fa}}
summary {{cursor:pointer; font-weight:600}}
pre {{white-space:pre-wrap; overflow-wrap:anywhere; background:#f5f7fa; padding:14px; font-size:13px}}
img {{max-width:100%; height:auto; display:block}}
</style>
<header><div><strong>{APP_NAME}</strong><nav>
<a href="#structure">结构精修结果</a><a href="#fit">拟合与差谱</a><a href="#files">补充材料</a><a href="#parameters">完整参数</a>
</nav></div></header>
<main>'''
    summary_content=f'''<h1>单谱精修报告</h1>
<section aria-label="结果摘要">
<p><span class="rwp">Rwp {rwp_label}</span>　{escape(mode)} · {phase_count} 相</p>
<p>{escape(quality_text)}</p>
<p class="caption">{escape(status.get('message',''))}</p>
{''.join('<p class="caption">'+escape(line)+'</p>' for line in review_lines.splitlines())}
</section>
<section id="composition"><h2>'''+escape(result['mass_label'])+'</h2>'
    if fractions:
        summary_content+='<div class="scroll"><table><thead><tr><th>物相</th><th>CIF 文件</th><th>质量分数</th><th>模型内标准不确定度</th></tr></thead><tbody>'
        for name,(value,sigma) in fractions.items():
            mass=f'{100*value:.4f} wt.%' if value is not None else '—'
            error=f'{100*sigma:.4f} 个百分点' if sigma is not None else '—'
            summary_content+='<tr>'+''.join('<td>'+escape(str(cell))+'</td>' for cell in (name,mapping.get(name,name),mass,error))+'</tr>'
        summary_content+='</tbody></table></div>'
    else:
        summary_content+='<p>无可报告的质量分数。</p>'
    summary_content+='</section>'
    fit_section='<section id="fit"><h2>拟合与差谱</h2>'
    if refined and (folder/'fit.png').exists():
        fit_section+='<img src="fit.png" alt="观测、计算、差值曲线和逐相布拉格反射位置">'
    else:
        fit_section+='<p>本次运行没有生成保留模型的拟合曲线。</p>'
    fit_section+='</section>'
    compact_css='''body {font-family:"Microsoft YaHei UI",sans-serif; margin:14px; color:#19253a; background:#fff}
h1 {font-size:22px; margin:0 0 10px} h2 {font-size:16px; margin:8px 0}
p {margin:5px 0} .rwp {font-size:21px; color:#2458be; font-weight:bold}
.caption {color:#4b5d73} table {border-collapse:collapse; width:100%; font-size:13px}
td,th {border-bottom:1px solid #dce3ed; padding:6px; text-align:left} th {background:#f5f7fa}
img {width:100%; height:auto}'''
    summary='<html lang="zh-CN"><head><meta charset="utf-8"><style>'+compact_css+'</style></head><body>'
    summary+=summary_content+fit_section+structure_html+'</body></html>'
    (folder/'summary.html').write_text(summary,encoding='utf-8')
    page+=summary_content+structure_html+fit_section+'<details><summary>运行详情与标称比例对照</summary><pre>'+escape(report.replace(structure_md,''))+'</pre></details>'
    logfile=folder/'decision_log.jsonl'
    if logfile.exists():
        events=[json.loads(line) for line in logfile.read_text(encoding='utf-8').splitlines() if line.strip()]
        (folder/'decision_log.json').write_text(json.dumps(events,ensure_ascii=False,indent=2),encoding='utf-8')
        page+='<h2>可追溯视觉门控日志</h2>'
        for event in events:
            page+='<details><summary>'+html.escape(str(event.get('event'))+' '+str(event.get('stage','')))+' </summary><pre>'+html.escape(json.dumps(event,ensure_ascii=False,indent=2))+'</pre>'
            if event.get('event')=='proposal':
                for evidence in event.get('evidence',[]):
                    images=[('operator_path','操作者图')]
                    if event.get('proposal',{}).get('source')=='vlm':
                        images.append(('vlm_path','VLM 输入图（数值刻度隐藏）'))
                    for key,label in images:
                        src=evidence[key].replace('\\','/')
                        page+='<p>'+label+'：'+html.escape(evidence['id'])+'</p><img loading="lazy" src="'+html.escape(src,quote=True)+'" alt="'+label+'">'
            page+='</details>'
        report+='\n\n## 视觉证据链\n\n详见 decision_log.jsonl / decision_log.json 与 evidence/。HTML 报告嵌入各阶段证据图和取得 VLM 回复时使用的输入图。\n'
        (folder/'report.md').write_text(report,encoding='utf-8')
    page+='<details><summary>所有最终参数</summary><div class="scroll" id="parameters"><table><tr><th>类别</th><th>参数</th><th>最终值</th><th>精修状态</th><th>标准不确定度</th><th>单位</th></tr>'+parameter_html+'</table></div></details></main></html>'
    (folder/'report.html').write_text(page,encoding='utf-8')
    return len(rows)
