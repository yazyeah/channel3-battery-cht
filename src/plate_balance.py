"""Heat crossing selected x planes in the aluminium by a boundary balance.

Project each Fluent boundary face onto the portion with X <= x. The wall heat
is piecewise constant over a face. For each clipping plane solve the area
problem both by direct clipping and by triangular area fractions. This avoids
displacing the control plane to a row of face centres.
"""
from pathlib import Path
import gc
import math
import json
import sys
import numpy as np
from cff import Pair
from audit import ROOT, readj,table,write,sha


def triangle_area(v):
    return .5*np.linalg.norm(np.cross(v[:,1]-v[:,0],v[:,2]-v[:,0]),axis=1)


def subareas(vertices,xx):
    a,b,c=np.sort(vertices[:,:,0],axis=1).T
    f=np.zeros(len(a))
    f[c<=xx]=1.
    lo=(a<xx)&(xx<b)
    hi=(b<=xx)&(xx<c)
    # A triangle of constant x belongs wholly to just one side.
    f[lo]=(xx-a[lo])**2/((b[lo]-a[lo])*(c[lo]-a[lo]))
    f[hi]=1.-(c[hi]-xx)**2/((c[hi]-a[hi])*(c[hi]-b[hi]))
    assert np.isfinite(f).all() and np.min(f)>=-1.e-12 and np.max(f)<=1.+1.e-12
    return f*triangle_area(vertices)


def clip(poly,xx):
    new=[]
    a=poly[-1]
    for b in poly:
        if (a[0]<=xx)!=(b[0]<=xx):
            new.append(a+(xx-a[0])/(b[0]-a[0])*(b-a))
        if b[0]<=xx:
            new.append(b)
        a=b
    if len(new)<3:return 0.
    x=np.asarray(new)-new[0]
    return .5*np.linalg.norm(np.cross(x[1:-1],x[2:]).sum(axis=0))


def coverage(v,faces,xx):
    xmin,xmax=v[:,:,0].min(axis=1),v[:,:,0].max(axis=1)
    f=(xmax<=xx).astype(float)
    crossing=np.flatnonzero((xmin<=xx)&(xmax>xx))
    if len(crossing):
        clipped=np.asarray([clip(v[k],xx) for k in crossing])
        f[crossing]=clipped/faces[crossing]
    area=subareas(v[:,[0,1,2]],xx)
    if v.shape[1]==4:area+=subareas(v[:,[0,2,3]],xx)
    error=np.max(abs(f-area/faces))
    if error>2.e-8:raise ValueError(('nonplanarity or clipping',error))
    return f,area/faces,error


def partition(pair,name,planes):
    _,area,(n,ix)=pair.surface(name)
    q=pair.face('HEAT_FLUX',name)
    base=np.cumsum(np.r_[0,n[:-1]])
    clipped=np.zeros(len(planes))
    exact=clipped.copy()
    err=0.
    total_area=0.
    for size in np.unique(n):
        assert size in (3,4),size
        chosen=np.flatnonzero(n==size)
        p=pair.nodes[ix[base[chosen,None]+np.arange(size)[None,:]]]
        total_area+=area[chosen].sum()
        for j,mm in enumerate(planes):
            f,g,e=coverage(p,area[chosen],mm*.001)
            err=max(err,e)
            clipped[j]+=q[chosen] @ f
            exact[j]+=math.fsum(q[chosen]*g)
    assert np.allclose(clipped,exact,atol=1e-8,rtol=1e-11)
    assert abs(total_area-area.sum())<1.e-12
    assert abs(clipped[-1]-q.sum())<1.e-8,(name,clipped[-1],q.sum())
    return clipped,exact,err


def unit(job):
    w=ROOT/'work'/job
    r=readj(ROOT/'results'/job/'summary.json')
    assert r['tests_failed']==0
    # Same locations as the native Fluent group of five vertical plate cuts.
    planes=[40.,110.,180.,250.,320.,366.]
    face_groups={'from_cells_W':['cell-base-shadow'],
                 'from_air_W':['bottom','plate-edge','cap-edge','lip'],
                 'to_liquid_W':['pipe-a','pipe-b','pipe-c']}
    clip_sums={}
    triangle_sums={}
    worst=0.
    with Pair(w/'Channel3.cas.h5') as p:
        for group,surfaces in face_groups.items():
            clip_sums[group]=np.zeros(len(planes))
            triangle_sums[group]=np.zeros(len(planes))
            for k in surfaces:
                first,second,e=partition(p,k,planes)
                assert first[-1]>0, (k,first[-1])
                clip_sums[group]+=first
                triangle_sums[group]+=second
                worst=max(e,worst)
    def build(values):
        out=[]
        for i,x in enumerate(planes):
            take={k:v[i] for k,v in values.items()}
            delta=take['from_cells_W']+take['from_air_W']-take['to_liquid_W']
            out.append(dict(x_mm=x,**take,axial_W=delta))
        return out
    a,b=build(clip_sums),build(triangle_sums)
    for key in a[-1]:
        assert max(abs(u[key]-v[key]) for u,v in zip(a,b))<1.e-8
    for k,ref in [('from_cells_W',r['qcontact']),('to_liquid_W',r['qfluid']),('from_air_W',-r['qambient_plate']),('axial_W',0.)]:
        assert abs(a[-1][k]-ref)<2.e-6,(k,ref,a[-1][k])
    o=ROOT/'results'/job
    table(o/'plate_sections.csv',a)
    table(o/'plate_sections_triangle.csv',b)
    print(job,'axial power',np.round([r['axial_W'] for r in a],5),'maximum face fraction difference',worst,flush=True)
    return a,b,worst


def main():
    folder=ROOT/'results/verification'
    review=[]
    for mesh in ('coarse','medium','fine'):
        pair=[]
        for rep in 'ab':
            pair.append(unit('sst_'+mesh+'_'+rep))
            gc.collect()
        assert pair[0]==pair[1]
        for row in pair[0][0]:review.append(dict(mesh=mesh,**row))
    table(folder/'plate_sections.csv',review)


if __name__=='__main__':
    main()
