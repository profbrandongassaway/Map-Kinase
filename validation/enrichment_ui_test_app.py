"""Real app test entry point; instrumentation exists only in this harness."""
import json,os,threading,time
from pathlib import Path
import MapKinase_WebApp.enrichment.session as bridge

original=bridge.enrich
log=Path(os.environ['ENRICHMENT_TEST_LOG'])
lock=threading.Lock()

def monitored(**kwargs):
    with lock:
        with log.open('a',encoding='utf-8') as f:f.write(json.dumps(dict(event='started',comparisons=kwargs.get('comparisons')))+'\n')
    try:
        while (log.parent/'hold_job').exists():
            if kwargs['cancelled']():raise InterruptedError('Enrichment cancelled')
            time.sleep(.01)
        result=original(**kwargs)
    except BaseException as exc:
        with log.open('a',encoding='utf-8') as f:f.write(json.dumps(dict(event='error',reason=str(exc)))+'\n')
        raise
    with lock:
        with log.open('a',encoding='utf-8') as f:f.write(json.dumps(dict(event='completed',rows=result['rows']))+'\n')
    return result

bridge.enrich=monitored
from MapKinase_WebApp.m5_main_ui import _run_uvicorn_app

if __name__=='__main__':_run_uvicorn_app()
