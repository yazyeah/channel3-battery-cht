"""Independent graph Laplacian and banded Cholesky solution for every sheet placement."""
import sys,csv,json
from itertools import combinations
from pathlib import Path
import numpy as np
from scipy.linalg import solveh_banded
from scipy.sparse import coo_matrix
from geometry import ROOT
from audit import table,write

def graph(places,nx,nz,thickness=None,base_temperature=296.):
    w=.148
    dz=.115/nz
    span=[];owned=[]
    for j in range(1,13):
        span.extend([.028/nx]*nx);owned.extend([j]*nx)
        if j in places:
            owned.append(0)
            span.append(.001 if thickness is None else thickness[places.index(j)])
    dx=np.tile(span,nz)
    nc=len(span)
    ids=np.tile(owned,nz)
    array=np.arange(nc*nz).reshape(nz,nc)
    source=np.where(ids,24000.,0.)*dz*w*dx
    kx=np.where(ids,14.9,225.94)
    kz=np.where(ids,.9,225.94)
    p=array[:,:-1].ravel()
    q=p+1
    gh=(2*w*dz)/(dx[p]/kx[p]+dx[q]/kx[q])
    s=array[:-1,:].ravel()
    t=s+nc
    gv=dx[s]*w*kz[s]/dz
    loss=10.*dx*dz
    ends=array[:,[0,-1]].ravel()
    loss[ends]+=dz*w/(.2+dx[ends]/(2*kx[ends]))
    top=array[-1]
    loss[top]+=w*dx[top]/(.2+.5*dz/kz[top])
    base=array[0]
    gb=2*w*dx[base]*kz[base]/dz
    # Shift the unknown by 300 K to avoid cancellation in the independent solve.
    rhs=source.copy()
    rhs[base]-=gb*(300.-base_temperature)
    band=np.zeros((nc+1,len(dx)))
    band[0,:]=loss
    band[0,base]+=gb
    for a,b,g in [(p,q,gh),(s,t,gv)]:
        band[0,a]+=g
        band[0,b]+=g
        band[b-a,a]-=g
    sol=solveh_banded(band,rhs,lower=True,check_finite=False,overwrite_ab=True)
    qc=gb.dot(sol[base]+(300.-base_temperature))
    qe=loss.dot(sol)
    assert abs(qc+qe-source.sum())<1e-7
    T=sol+300.
    cell=T[ids>0].reshape(nz,12,nx)
    return dict(peak=cell.max(),mean=cell.mean(),spread=np.ptp(cell.mean(axis=(0,2))),Qbase=qc,ext=qe),T.reshape(nz,nc)

def compare():
    path=ROOT/'results'/'screen'
    checks=[]
    for level,(nx,nz) in enumerate([(4,24),(8,48)],1):
        ref=list(csv.DictReader((path/('level%d.csv'%level)).read_text().splitlines()))
        bypos={r['positions']:r for r in ref}
        estimates=[]
        for places in combinations(range(1,12),6):
            key='-'.join(str(i) for i in places)
            alt,T=graph(places,nx,nz)
            r=bypos[key]
            checks.append(dict(level=level,positions=key,**{k:abs(alt[k]-float(r[k])) for k in alt}))
            estimates.append(dict(positions=key,**alt))
        order=sorted(estimates,key=lambda r:(round(r['peak'],7),round(r['spread'],7),r['positions']))
        table(path/f'independent{level}.csv',order)
        print(level,'first two',order[:2],flush=True)
        assert order[0]['positions']==ref[0]['positions']
    table(path/'differences.csv',checks)
    maxs={k:float(max(v[k] for v in checks)) for k in ('peak','mean','spread','Qbase','ext')}
    write(path/'independent_errors.json',maxs)
    print('maximum difference',maxs)
    assert max(maxs.values())<1.e-6
if __name__=='__main__':compare()

