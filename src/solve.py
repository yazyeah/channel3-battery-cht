"""Production worker. Executed inside Fluent via inside.py."""
import os, time
from model import setup, ports, methods
from measure import metrics, field_export

ins,outs=setup(s,cfg,note,save)
sl=s.solution
if not cfg.get('read_data'):
    sl.initialization.hybrid_initialize()
    note('Hybrid initialisation complete')

def residual_rows():
    import re
    files=sorted(wd.glob('fluent-*.trn'),key=lambda p:p.stat().st_mtime,reverse=True)
    rows=[]
    if files:
        for line in files[0].read_text(encoding='latin1',errors='replace').splitlines():
            cols=line.split()
            if len(cols)>=8 and cols[0].isdigit() and ':' in cols[-2] and 'e' in cols[1].lower():
                try: rows.append([int(cols[0])]+[float(v) for v in cols[1:-2]])
                except ValueError: pass
    return rows

def checkpoint(name):
    path=wd/(name+'.cas.h5')
    s.file.write_case_data(file_name=path.as_posix())
    for ext in ('.cas.h5','.dat.h5'):
        p=wd/(name+ext)
        if not p.is_file() or p.stat().st_size<1024:
            raise RuntimeError('Missing '+p.name)

def brief(prefix,history):
    v=metrics(s,cfg,ins,outs,False)
    rr=residual_rows()
    last=rr[-1] if rr else []
    history.append({'stage':prefix,'iteration':last[0] if last else None,'residuals':last[1:],'values':v})
    save('history',history)
    note('%s step=%s peak=%.7f K, outlet=%.7f K, pressure=%.6f Pa, net heat=%.7g W'%(prefix,str(last[:1]),v['temp_max']['cells'],v['port_temp'][outs[0]],v['pressure'][ins[0]],v['heat']['Net']))
    return last

history=[]
step=cfg.get('block',50)
for i in range(cfg.get('max_blocks',16)):
    sl.run_calculation.iterate(iter_count=step)
    last=brief('solve',history)
    if len(last)>=6:
        e=last[5]
        flow=max(last[1:5]+last[6:])
        if flow<cfg.get('tol',2e-7) and e<cfg.get('etol',1.e-8):
            break
        if flow<1.e-6 and e>cfg.get('etol',1.e-8) and e<1.e-7 and abs(history[-1]['values']['heat']['Net'])<.001:
            sl.controls.under_relaxation['temperature']=.9
            note('Damped final scalar corrections')
    if i in (6,12):
        checkpoint('backup')
else:
    note('Reached iteration cap. Review before use.')
if cfg.get('confirmation',True):
    eq=sl.monitor.residual.equations
    for name in eq.get_object_names():
        eq[name].check_convergence=False
    for i in range(2):
        sl.run_calculation.iterate(iter_count=25)
        last=brief('confirmation',history)
    for name in eq.get_object_names():
        eq[name].check_convergence=True
stem=cfg.get('name','Channel3')
save('residual_history',residual_rows())
checkpoint(stem)
note('Case and data written')
vals=metrics(s,cfg,ins,outs)
save('metrics',vals)
if cfg.get('export',True):
    field_export(s,save,(wd/'fields.csv').as_posix())
note('End of volume and surface reports')
