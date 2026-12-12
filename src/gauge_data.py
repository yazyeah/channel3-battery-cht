"""Compact point cloud for two constrained six-sheet thickness studies."""
import csv, io, gzip, json, math, sys
from pathlib import Path
import numpy as np
from audit import ROOT,readj,write,sha


def encode(widths,mm):
    ticks=[round(w*20/mm)-16 for w in widths]
    assert sum(ticks)==24 and all(0<=n<=8 for n in ticks)
    assert all(abs((16+t)*mm/20.-w)<1e-8 for t,w in zip(ticks,widths))
    return sum(val*9**i for i,val in enumerate(ticks))


def pool(mm):
    path=ROOT/'results/screen'/('tailored'+str(mm))
    public=ROOT/'data/design'
    base='tailored'+str(mm)
    here=(path/'overview.json').is_file()
    record=readj(path/'overview.json' if here else public/(base+'.json'))
    source=np.loadtxt(path/'boundary.csv' if here else public/('boundary_'+base+'.csv'),delimiter=',',skiprows=1)
    candidates=path/'candidates_48.csv.gz' if here else public/(base+'_48.csv.gz')
    assert source.shape==(60,2) and np.all(np.diff(source[:,0])>0)
    assert min(source[:,1])>294. and max(source[:,1])<300.
    rows=[]
    best=[]
    with gzip.open(candidates,'rt') as input:
        for j,row in enumerate(csv.DictReader(input)):
            widths=[float(row['t'+str(i)+'_mm']) for i in [1,3,5,7,9,11]]
            key=encode(widths,mm)
            if int(row['frontier']):best.append(j)
            rows.append([key]+[float(row[k]) for k in ['peak_K','spread_K','mean_K','base_W','air_W']])
    q=np.array(rows)
    assert q.shape==(32661,6)
    assert len(set(q[:,0]))==len(q)
    assert np.min(np.diff(q[:,1]))>-1.e-7
    assert np.max(abs(q[:,4]+q[:,5]-137.24928))<2.e-6
    frontier=np.flatnonzero(np.r_[True,np.diff(np.minimum.accumulate(q[:,2]))<0]).tolist()
    assert best==frontier
    targets={}
    for name in ('uniform','min_peak','min_spread'):
        v=record['levels'][1][name]
        code=encode(v['gauges'],mm)
        target=np.flatnonzero(q[:,0]==code)
        assert len(target)==1
        targets[name]=int(target[0])
        assert abs(q[target[0],1]-v['peak'])<1.e-8
        assert abs(q[target[0],2]-v['spread'])<1.e-8
    assert targets['min_peak']==0 and targets['min_spread']==int(q[:,2].argmin())
    meta=dict(nominal=mm,total_mm=6*mm,field='widths'+str(mm),count=len(q),active=best,
              boundary=source.tolist(),targets=targets,
              tRange=[294,5*math.ceil(float(max(q[:,1]))/5)])
    return meta,q


def publish(add):
    sets=[mm for mm in (1,4) if (ROOT/'results/screen'/('tailored'+str(mm))/'overview.json').is_file()
          or (ROOT/'data/design'/('tailored'+str(mm)+'.json')).is_file()]
    catalog=[]
    for mm in sets:
        meta,q=pool(mm)
        add(meta['field'],q)
        catalog.append(meta)
    return catalog


if __name__=='__main__':
    for arg in sys.argv[1:]:
        mm=int(arg)
        item,q=pool(mm)
        p=ROOT/'results/screen'/('tailored'+str(mm))
        write(p/'chart.json',item)
        q.astype('<f8').tofile(p/'chart.bin')
        print(mm,item['count'],item['targets'],item['active'],item['tRange'])
