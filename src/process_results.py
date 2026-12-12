"""Run the independent postprocessing and compare matching independent solves."""
from pathlib import Path
import sys, json, argparse, csv
import numpy as np
from audit import ROOT,readj,write,table,audit
from compare import compare
from specification import parameters,constants
from thermal_check import test
from stations import run as extract
import gc

def supplemental(stem):
    dirs=[ROOT/'results'/(stem+'_'+j) for j in 'ab']
    reports=[]
    for file in ['stations.csv','bend.csv','branches.csv','cell_summary.csv','robin.csv']:
        if not (dirs[0]/file).exists():continue
        one,two=[list(csv.DictReader((d/file).read_text().splitlines())) for d in dirs]
        assert len(one)==len(two)
        for name in one[0]:
            if name=='branch' or one[0][name]=='':
                assert [r[name] for r in one]==[r[name] for r in two]
                continue
            a=np.array([float(r[name]) for r in one])
            b=np.array([float(r[name]) for r in two])
            tol=1.e-6*max(1.,np.max(abs(a)))
            if name in ('flux_max_W_m2','flux_mean_W_m2'):tol=max(tol,.01)
            delta=abs(a-b)
            reports.append(dict(group=file,quantity=name,count=len(a),max_abs=delta.max(),
                         max_index=delta.argmax(),rms=np.sqrt(np.mean(delta**2)),tolerance=tol,passed=delta.max()<=tol))
    table(ROOT/'results'/'paired'/stem/'auxiliary.csv',reports)
    issues=[i for i in reports if not i['passed']]
    if issues:print('Revisit',issues)
    assert not issues

def run(job,force=False):
    path=ROOT/'work'/job
    dest=ROOT/'results'/job
    assert readj(path/'done.json')['ok']
    cfg=readj(path/'config.json')
    parameters(job)
    if force or not (path/'mapped.npz').is_file() or not (dest/'summary.json').is_file():
        audit(job)
        gc.collect()
    if not cfg.get('positions') and cfg.get('kz',.9)==.9 and cfg.get('h',5.)==5.:
        test(job)
        gc.collect()
    extract(job)
    gc.collect()
    alt=job[:-1]+('a' if job.endswith('_b') else 'b')
    if (ROOT/'results'/alt/'stations.csv').is_file() and job[-2:] in ['_a','_b']:
        compare(job[:-2])
        supplemental(job[:-2])
        gc.collect()
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('jobs',nargs='*')
    p.add_argument('--plan',type=Path)
    p.add_argument('--force',action='store_true')
    args=p.parse_args()
    jobs=args.jobs
    if args.plan:jobs.extend([it['job'] for it in readj(args.plan)])
    for name in jobs:run(name,args.force)

