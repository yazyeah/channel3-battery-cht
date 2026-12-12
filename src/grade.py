"""Redistribute a fixed total sheet width using a measured, width-averaged plate boundary."""
import os,sys
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import argparse
from itertools import product
import numpy as np
from pathlib import Path
from design import screen
from recheck_screen import graph
from audit import ROOT,table,write,readj
from cff import Pair
from experiments import pair,write as plan
from mesh import main as build
from model import fin_width
POS=(1,3,5,7,9,11)
def base_curve(job):
    path=ROOT/'work'/job
    cfg=readj(path/'config.json')
    assert cfg.get('positions')==list(POS)
    assert not cfg.get('contact_thickness')
    with Pair(path/'Channel3.cas.h5') as c:
        points=[]
        for name in ['cell-base-shadow','fin-foot']:
            p=c.face_values(name)
            points.append(np.column_stack([p['x'][:,0]*1.e3,p['A'],p['T']]))
        X,A,T=np.concatenate(points,axis=0).T
        assert np.isclose(A.sum(),(.336+fin_width(cfg))*.148,rtol=1e-11,atol=1e-12)
        x,ind=np.unique(X.round(7),return_inverse=True)
        y=np.bincount(ind,weights=A*T)/np.bincount(ind,weights=A)
        assert np.all(np.diff(x)>0)
        return np.column_stack([x,y])
def sample(xy,vals,nx,nz):
    widths=tuple(u*.001 for u in vals)
    X=[(366.-336.-sum(vals))/2.]
    for j in range(1,13):
        start=X[-1]
        for i in range(nx):
            X.append(start+(i+1)*28./nx)
        if j in POS:X.append(X[-1]+vals[POS.index(j)])
    xx=.5*(np.array(X[1:])+np.array(X[:-1]))
    Tbase=np.interp(xx,*xy.T)
    a=screen(POS,nx,nz,Tbase=Tbase,thick=widths)
    b,T=graph(POS,nx,nz,widths,Tbase)
    assert np.allclose(a['X']+X[0],xx,atol=1.e-9,rtol=0)
    err=float(np.max(abs(T-a['T'])))
    for key in b:assert abs(a[key]-b[key])<1.e-7
    assert err<1.e-7
    return dict(t1_mm=vals[0],t2_mm=vals[1],t3_mm=vals[2],**b,error=err)
def optimise(stem,mm=4.,dest='grade'):
    out=ROOT/'results'/'screen'/dest
    out.mkdir(exist_ok=True,parents=True)
    xy=base_curve(stem+'_a')
    xy2=base_curve(stem+'_b')
    assert np.allclose(xy,xy2,atol=1.e-10,rtol=0)
    table(out/'plate.csv',[dict(x_mm=x,T_K=y) for x,y in xy])
    summary=[]
    for nx,nz in [(4,24),(8,48)]:
        rows=[]
        for i,j in product(range(-8,9),repeat=2):
            k=-i-j
            if abs(k)>8:continue
            ts=[mm*(1.+v/32.) for v in (i,j,k,k,j,i)]
            assert sum(ts)==6*mm
            row=sample(xy,ts,nx,nz)
            rows.append(row)
        rows.sort(key=lambda r:(round(r['peak'],7),round(r['spread'],7)))
        assert len(rows)==217
        uniform=next(u for u in rows if u['t1_mm']==u['t2_mm']==u['t3_mm'])
        optimum=rows[0]
        # Keep a separate Pareto set. All candidates use the same aluminium volume.
        best=np.inf
        for q in rows:
            q['nondominated']=bool(q['spread']<best)
            best=min(best,q['spread'])
        table(out/f'layout_{nz}.csv',rows)
        rec=dict(nx=nx,nz=nz,layouts=len(rows),uniform=uniform,min_peak=optimum,
                 min_range=min(rows,key=lambda q:q['spread']))
        summary.append(rec)
        print(nx,nz,'uniform',uniform,'min peak',optimum,'min range',rec['min_range'],flush=True)
    write(out/'summary.json',summary)
    return [optimum[k] for k in ['t1_mm','t2_mm','t3_mm','t3_mm','t2_mm','t1_mm']]
def prepare(vals,grid):
    assert sum(vals)==24.
    build(grid,POS,vals,'_graded')
    plan('graded_'+grid,pair('fin_'+grid+'_graded',grid+'_graded',positions=list(POS),insert_width_mm=vals))
if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('--source',default='fin_coarse_thick4')
    arg.add_argument('--width',type=float,default=4.)
    arg.add_argument('--dest',default='grade')
    arg.add_argument('--build',nargs='+')
    a=arg.parse_args()
    vals=optimise(a.source,a.width,a.dest)
    if a.build:
        assert a.source=='fin_coarse_thick4' and a.width==4.
        for grid in a.build:prepare(vals,grid)

