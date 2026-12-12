"""Screen six identical intercell sheets at fixed added mass using a conservative width-averaged model."""
from itertools import combinations
from pathlib import Path
from math import comb
import argparse, json, csv, time
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve
from geometry import ROOT

def screen(positions,nx=5,nz=30,Tbase=296.,ambient=300.,thick=.001):
    # Harmonic interface conductances. All dimensions are in metres.
    H=.115
    W=.148
    dz=H/nz
    dx=[]
    aluminium=[]
    for i in range(1,13):
        dx.extend([.028/nx]*nx)
        aluminium.extend([False]*nx)
        if i in positions:
            dx.append(thick[positions.index(i)] if isinstance(thick,(list,tuple)) else thick)
            aluminium.append(True)
    dx=np.array(dx)
    al=np.array(aluminium)
    kx=np.where(al,225.94,14.9)
    kz=np.where(al,225.94,.9)
    h=5.
    q=np.where(al,0.,24000.)
    gx=W*dz/(.5*dx[:-1]/kx[:-1]+.5*dx[1:]/kx[1:])
    gz=kz*W*dx/dz
    num=len(dx)
    gy=2*h*dx*dz
    ge=dz*W/(.5*dx[0]/kx[0]+1/h)
    gt=dx*W/(.5*dz/kz+1/h)
    heat_all=np.tile(q*W*dx*dz,(nz,1))
    loss=np.tile(gy,(nz,1))
    loss[:,[0,-1]]+=ge
    loss[-1]+=gt
    rhs=heat_all+loss*ambient
    rhs[0]+=2*gz*Tbase
    main=loss.copy()
    main[0]+=2*gz
    main[:,:-1]+=gx
    main[:,1:]+=gx
    main[1:]+=gz
    main[:-1]+=gz
    horiz=np.tile(np.r_[gx,0.],nz)[:-1]
    vert=np.tile(gz,nz-1)
    A=diags([-vert,-horiz,main.ravel(),-horiz,-vert],[-num,-1,0,1,num],format='csc')
    T=spsolve(A,rhs.ravel()).reshape(nz,num)
    Qbase=(2*gz*(T[0]-Tbase)).sum()
    Qair=np.sum(loss*(T-ambient))
    assert abs(Qbase+Qair-137.24928)<2.e-6,(positions,Qbase,Qair)
    means=T[:,~al].reshape(nz,12,nx).mean(axis=(0,2))
    peaks=T[:,~al].reshape(nz,12,nx).max(axis=(0,2))
    return dict(peak=peaks.max(),spread=np.ptp(means),mean=means.mean(),Qbase=Qbase,ext=Qair,cell_max=peaks,cell_avg=means,
                X=(np.cumsum(dx)-.5*dx)*1000.,z=(np.arange(nz)+.5)*dz*1000.,T=T)

def run(count=6):
    out=ROOT/'results'/'screen'
    out.mkdir(exist_ok=True,parents=True)
    levels=[(4,24),(8,48)]
    rankings=[]
    for level,(nx,nz) in enumerate(levels):
        tab=[]
        for v in combinations(range(1,12),count):
            res=screen(v,nx,nz)
            row=dict(positions='-'.join(map(str,v)),**{a:float(res[a]) for a in ('peak','spread','mean','Qbase','ext')})
            tab.append(row)
        tab.sort(key=lambda r:(round(r['peak'],7),round(r['spread'],7),r['positions']))
        assert len(tab)==comb(11,count)
        rankings.append(tab)
        with (out/f'level{level+1}.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=tab[0].keys())
            w.writeheader()
            w.writerows(tab)
        print(nx,nz,tab[:2],tab[-1],flush=True)
    bypos={r['positions']:r for r in rankings[0]}
    diff=np.array([r['peak']-bypos[r['positions']]['peak'] for r in rankings[1]])
    sel=rankings[1][0]['positions']
    v=tuple(map(int,sel.split('-')))
    r=screen(v,12,72)
    check=screen(v,8,48,Tbase=297.)
    ref=dict(count=len(tab),nx=[4,8],nz=[24,48],pick=sel,second=rankings[1][1]['positions'],
        max_discrepancy=float(abs(diff).max()),delta_top2=tab[1]['peak']-tab[0]['peak'],
        pk_12_72=r['peak'],pk_297=check['peak'],best_repeat=rankings[0][0]['positions']==sel,
        budget_kg=count*.001*.115*.148*2698.)
    (out/'summary.json').write_text(json.dumps(ref,indent=2))
    print(ref)

if __name__=='__main__':
    run()
