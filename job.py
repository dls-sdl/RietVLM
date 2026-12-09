import sys,json,traceback
from pathlib import Path
from anchor_workflow import execute
from reporting import export_report
from engine import write_json

if __name__=='__main__':
    folder=Path(sys.argv[1]);payload=json.loads(sys.stdin.read())
    try:
        execute(folder,payload['config'],payload.get('key',''))
    except Exception as e:
        traceback.print_exc()
        write_json(folder/'status.json',{'status':'failed','message':type(e).__name__+': '+str(e),'history':[]})
    finally:
        payload.pop('key',None)
    try:
        count=export_report(folder)
        write_json(folder/'delivery.json',{'complete':True,'parameter_rows':count})
    except Exception as e:
        traceback.print_exc()
        write_json(folder/'delivery.json',{'complete':False,'error':type(e).__name__+': '+str(e)})
        sys.exit(2)
