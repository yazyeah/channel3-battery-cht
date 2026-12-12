"""Fixed-mass variations of all six sheet gauges on a prescribed plate trace.

Each gauge is 80 to 120 percent of nominal, in five-percent increments.
The cold-plate boundary is frozen at the width average of the equally
spaced, constant-thickness three-dimensional solution of the same mass.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import argparse
import csv
import gzip
import json
import math
import time
from pathlib import Path
from itertools import product
import numpy as np
from grade import POS,base_curve
from experiments import pair,write as plan
from mesh import main as build
from design import screen
from recheck_screen import graph
from audit import ROOT,table,write,sha,readj

TAGS={1:'even',4:'thick4'}
SUFFIX={1:'tailored1',4:'tailored4'}


def departures():
    # Coefficient of x^24 in (1+x+...+x^8)^6, via inclusion-exclusion.
    count=sum((-1)**k*math.comb(6,k)*math.comb(29-9*k,5) for k in range(3))
    result=[u+(-sum(u),) for u in product(range(-4,5),repeat=5) if abs(sum(u))<=4]
    assert len(set(result))==count==32661
    return result


def trace(mm,out,release):
    if release:
        f=ROOT/'data/design'/('boundary_'+SUFFIX[mm]+'.csv')
        xy=np.loadtxt(f,delimiter=',',skiprows=1)
    else:
        stem='fin_coarse_'+TAGS[mm]
        cert=readj(ROOT/'results/paired'/stem/'summary.json')
        assert not cert['failed_checks'] and cert['tests']==cert['exact_groups']
        xy=base_curve(stem+'_a')
        assert np.array_equal(xy,base_curve(stem+'_b'))
    assert np.all(np.diff(xy[:,0])>0)
    assert len(xy)==60 and xy[:,1].min()>293.15
    table(out/'boundary.csv',[dict(x_mm=x,base_K=y) for x,y in xy])
    return xy


def evaluate(mm,delta,xy,nx,nz,detail=False):
    # Construct both sets of column coordinates independently. The 2-D model
    # uses one column across each sheet in both discretisations.
    units=[mm*(20+i) for i in delta]
    widths=tuple(t/20000. for t in units)
    assert sum(units)==6*mm*20 and len(widths)==6
    origin=15.-3*mm
    X=[origin]
    for i in range(1,13):
        start=X[-1]
        X.extend(start+(j+1)*28/nx for j in range(nx))
        if i in POS:X.append(X[-1]+units[POS.index(i)]/20.)
    assert abs(X[-1]+origin-366.)<1e-10
    X=np.array(X)
    at=.5*(X[:-1]+X[1:])
    x2=np.concatenate([np.r_[np.full(2*nx+1,28./nx)] for i in range(6)])
    x2[nx::2*nx+1]=np.array(units)/20.
    second=origin+np.cumsum(x2)-x2*.5
    assert abs(at-second).max()<1e-10
    t1=np.interp(at,*xy.T)
    t2=np.interp(second,*xy.T)
    a=screen(POS,nx,nz,Tbase=t1,thick=widths)
    b,field=graph(POS,nx,nz,widths,t2)
    err=np.abs(field-a['T']).max()
    assert err<1e-7
    for key in b:assert abs(a[key]-b[key])<1e-7
    assert abs(origin+a['X']-at).max()<1e-10
    if detail:
        return dict(X=X.tolist(),z=a['z'].tolist(),base=t1.tolist(),
            temperatures=field.tolist(),means=a['cell_avg'].tolist(),peaks=a['cell_max'].tolist())
    info=dict(steps=tuple(int(v) for v in delta),gauges=[u/20. for u in units],
              peak=float(a['peak']),spread=float(a['spread']),mean=float(a['mean']),
              Qbase=float(a['Qbase']),Qair=float(a['ext']),error=float(err))
    return info


def minimise(mm,released=False,quick=False):
    out=ROOT/'results'/'screen'/SUFFIX[mm]
    out.mkdir(parents=True,exist_ok=True)
    source=trace(mm,out,released)
    start=time.perf_counter()
    output=[]
    for nx,nz in [(4,24),(8,48)]:
        records=[]
        for j,delta in enumerate(departures()):
            r=evaluate(mm,delta,source,nx,nz)
            records.append(r)
            if j%4000==0:print(SUFFIX[mm],nz,j,'cases',round(time.perf_counter()-start,2),'s',flush=True)
            if quick and j>=50:break
        if quick:continue
        ranking=lambda a:(round(a['peak'],7),round(a['spread'],7),a['steps'])
        records.sort(key=ranking)
        uniform=next(a for a in records if a['steps']==(0,)*6)
        minimum=records[0]
        closest=min(records,key=lambda r:(round(r['spread'],7),round(r['peak'],7),r['steps']))
        pareto=[]
        least=np.inf
        for r in records:
            r['frontier']=r['spread']<least
            if r['frontier']:
                pareto.append(r)
                least=r['spread']
        errors=max(a['error'] for a in records)
        desc=dict(nx=nx,nz=nz,nominal_mm=mm,configurations=len(records),
                  uniform=uniform,min_peak=minimum,min_spread=closest,frontier=pareto,
                  checks_per_case=(nx*12+6)*nz,largest_difference_K=errors)
        output.append(desc)
        assert errors<1.e-7
        path=out/f'candidates_{nz}.csv.gz'
        with gzip.GzipFile(filename=str(path),mode='wb',compresslevel=6,mtime=0) as compressed:
            compressed.write(b't1_mm,t3_mm,t5_mm,t7_mm,t9_mm,t11_mm,peak_K,spread_K,mean_K,base_W,air_W,frontier\n')
            for r in records:
                row=','.join(format(t,'.2f') for t in r['gauges'])
                metrics=','.join(format(r[k],'.10f') for k in ['peak','spread','mean','Qbase','Qair'])
                compressed.write((row+','+metrics+','+str(int(r['frontier']))+'\n').encode('ascii'))
        with gzip.open(path,'rt',encoding='ascii') as f:
            lines=csv.DictReader(f)
            count=0
            for n,record in enumerate(lines):
                assert math.isclose(float(record['peak_K']),records[n]['peak'],rel_tol=0.,abs_tol=6.e-11)
                assert abs(float(record['spread_K'])-records[n]['spread'])<6.e-11
                count+=1
            assert count==32661
        write(out/f'level_{nz}.json',desc)
        print(SUFFIX[mm],nz,'best peak',minimum,'uniform peak',uniform['peak'],
              'minimum spread',closest,'frontier size',len(pareto),flush=True)
    if quick:return
    picked=output[-1]['min_peak']
    for lab in ('uniform','min_peak','min_spread'):
        choice=output[-1][lab]
        write(out/(lab+'_map.json'),evaluate(mm,choice['steps'],source,8,48,True))
    cross=evaluate(mm,picked['steps'],source,4,24)
    points=sum(a['configurations']*a['checks_per_case'] for a in output)
    overview=dict(levels=output,chosen=picked,lower_grid=cross,points=points)
    write(out/'overview.json',overview)
    if released:
        reference=readj(ROOT/'data/design'/(SUFFIX[mm]+'.json'))
        assert picked['gauges']==reference['chosen']['gauges']
        for i in range(2):
            for lab in ('uniform','min_peak','min_spread'):
                for key in ('peak','spread','mean','Qbase','Qair'):
                    assert abs(output[i][lab][key]-reference['levels'][i][lab][key])<1.e-6
    return picked['gauges']


def prepare(mm,level,objective):
    tag=SUFFIX[mm]
    record=readj(ROOT/'results/screen'/tag/'overview.json')
    widths=record['levels'][-1]['min_'+objective]['gauges']
    if objective=='spread':
        assert widths!=record['chosen']['gauges']
        tag='balanced'+str(mm)
    assert len(widths)==len(POS) and abs(sum(widths)-6.*mm)<1.e-10
    original=[mm]*len(widths)
    if widths==original:raise ValueError('No new configuration')
    name=level+'_'+tag
    build(level,POS,widths,'_'+tag)
    plan(name,pair('fin_'+name,name,positions=list(POS),insert_width_mm=widths))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--nominal',type=int,choices=(1,4),required=True)
    parser.add_argument('--released',action='store_true')
    parser.add_argument('--quick',action='store_true')
    parser.add_argument('--objective',choices=('peak','spread'),default='peak')
    parser.add_argument('--mesh',nargs='+',choices=('coarse','medium','fine'))
    args=parser.parse_args()
    if args.mesh:
        for mesh in args.mesh:prepare(args.nominal,mesh,args.objective)
    else:
        minimise(args.nominal,args.released,args.quick)
