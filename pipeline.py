"""Web job entry point: optional expansion after the baseline has converged."""
import json,sys,shutil,copy
from pathlib import Path
from engine import run,write_json
from extended import extend

def pipeline(folder,config,key=''):
    folder=Path(folder)
    result=run(folder,config,key)
    if not config.get('expanded') or result['status']!='complete':return result
    write_json(folder/'baseline_status.json',result)
    baseline_result=copy.deepcopy(result)
    shutil.copyfile(folder/'accepted.gpx',folder/'baseline.gpx')
    baseline_history=list(result['history']);baseline_advice=list(result['advice'])
    result.update(status='running',message='基础精修已收敛，开始可回退的扩展参数试验')
    write_json(folder/'status.json',result)
    def progress(r):
        result['history']=baseline_history+[{'stage':v['group'],'attempt':v['attempt'],'rwp':v['rwp'],
            'relative_change':v['relative_change'],'accepted':not v['errors'],'errors':v['errors']} for v in r['history']]
        result['advice']=baseline_advice+r['advice']
        result['extension_groups']=r['groups']
        result['message']='扩展精修中；失败的可选参数组会完整回退，占位率固定'
        if 'current' in r:result['current']=r['current']
        write_json(folder/'status.json',result)
    try:
        expanded=extend(folder,folder/'expanded',key,
            groups=['lorentz_x','lorentz_y','axial','displacement','background8','texture_0','texture_1','uiso_0','uiso_1'],
            progress=progress,cycles=config.get('cycles',20),repeats=config.get('repeats',8),model=config.get('model',''),
            endpoint=config.get('vlm_endpoint',''))
        progress(expanded)
        for name in ['accepted.gpx','fit.png','curves.csv']:
            shutil.copyfile(folder/'expanded'/name,folder/name)
        result['current']=expanded['current'];result['mass_fractions']=expanded['mass_fractions']
        result['status']=expanded['status']
        result['message']='扩展试验结束；查看各组接受/回退记录。数值收敛不代表可靠定量。'
        result['extension_groups']=expanded['groups']
        result['completed'] += [g['group'] for g in expanded['groups'] if g['accepted']]
        write_json(folder/'status.json',result)
    except Exception as e:
        import traceback
        traceback.print_exc()
        result=baseline_result
        result.update(status='needs_review',message='扩展阶段异常；主目录保留基础结果。'+type(e).__name__)
        write_json(folder/'status.json',result)
    return result

if __name__=='__main__':
    payload=json.loads(sys.stdin.read())
    pipeline(sys.argv[1],payload['config'],payload.get('key',''))
