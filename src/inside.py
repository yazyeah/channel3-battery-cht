"""Fluent Cortex Python entry point."""
import sys, os, json, time, traceback
from pathlib import Path
wd=Path.cwd()
base=Path(os.environ['CW2_ROOT'])
cfg=json.loads((wd/'config.json').read_text())
def save(name,data):
    (wd/(name+'.json')).write_text(json.dumps(data,indent=2,default=str),encoding='utf-8')
def note(value):
    with (wd/'progress.txt').open('a',encoding='utf-8') as log:
        log.write(time.strftime('%H:%M:%S ')+str(value)+'\n')
try:
    sys.path.insert(0,str(Path(os.environ['FLUENT_PROD_DIR'])/'cortex/pylib'))
    import flsetup
    flsetup.insert_pyfluent_module_path()
    from flapi.flproxy import Proxy
    from flapi.generated.solver.settings_252 import root
    s=root()
    s.set_flproxy(Proxy)
    worker=base/'src'/(cfg['worker']+'.py')
    assert worker.parent==base/'src'
    note('Begin '+cfg['worker'])
    sys.path.insert(0,str(base/'src'))
    exec(compile(worker.read_text(encoding='utf8'),str(worker),'exec'))
    save('done',dict(ok=True))
    note('Finished')
except BaseException:
    (wd/'issue.log').write_text(traceback.format_exc(),encoding='utf-8')
    note(traceback.format_exc())
    save('done',dict(ok=False))
