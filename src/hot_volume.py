"""Control-volume selection and area statistics for cutaways and thermal regions.

Use actual cell volumes, not a grid-point count. Validate the browser's
visible surfaces against independent array differences in each direction.
"""
from pathlib import Path
import numpy as np
import csv
import json
import hashlib
import sys
import gzip
import re
from geometry import ROOT
from audit import readj,write,table,sha

V=ROOT/'results/verification'
F=ROOT/'work/atlas'


def inspect(rep):
    job='sst_fine_'+rep
    result=readj(ROOT/'results'/job/'summary.json')
    assert result['tests_failed']==0
    with np.load(ROOT/'work'/job/'mapped.npz') as fld:
        mask=fld['zone']==5
        order=(44,34,72)
        T=fld['T'][mask].reshape(order)
        vol=fld['vol'][mask].reshape(order)*1e9
        X=fld['xyz'][mask].reshape(order+(3,))
    v=np.linspace(0.,1.,45)
    x,y,z=np.linspace(15.,351.,73),np.linspace(-74.,74.,35),115.*(v-.38*np.sin(2*np.pi*v)/(2*np.pi))
    dx,dy,dz=np.diff(x),np.diff(y),np.diff(z)
    geom=dz[:,None,None]*dy[None,:,None]*dx[None,None,:]
    assert np.max(abs(vol-geom))<5.e-6
    assert abs(vol.sum()-336*148*115)<1e-4
    assert abs(T.max()-result['t_peak'])<1e-12
    assert abs(np.average(T,weights=vol)-result['t_mean'])<1e-7
    c=lambda u:.5*(u[1:]+u[:-1])
    for k,a in enumerate([c(x)[None,None,:],c(y)[None,:,None],c(z)[:,None,None]]):
        assert np.max(abs(X[:,:,:,k]-a))<1e-6
    face_area=(dy[None,:,None]*dx[None,None,:],dz[:,None,None]*dx[None,None,:],dz[:,None,None]*dy[None,:,None])
    def record(mask,value):
        U=T[mask]
        weights=vol[mask]
        G=geom[mask]
        mean=np.average(U,weights=weights)
        assert abs(mean-np.average(U,weights=G))<2e-7
        area=0.
        n=0
        for axis,dA in enumerate(face_area):
            # Boolean change across neighbouring volumes, padded with outside.
            sides=np.diff(mask,axis=axis,prepend=False,append=False)
            area+=np.sum(sides*dA)
            n+=np.count_nonzero(sides)
        return dict(parameter=value,faces=n,count=len(U),mean=mean,minimum=float(U.min()),
                  maximum=float(U.max()),skinArea=area,volume=weights.sum(),fraction=weights.sum()/vol.sum())
    cut=[]
    for h in range(len(z)-1):
        keep=~((X[:,:,:,0]>99.)&(X[:,:,:,0]<267.)&(X[:,:,:,1]<0.)&(X[:,:,:,2]>z[h+1]))
        cut.append(record(keep,h))
    # Reported values include round figures in kelvin and the 100 deg C isotherm.
    levels=[295.,300.,310.,320.,330.,340.,350.,360.,363.15,370.,373.15,375.,378.,379.,380.]
    hot=[record(T>t,t) for t in levels]
    assert abs(hot[levels.index(373.15)]['fraction']-result['hot_fraction'])<1.e-11
    # Additional direct field query, independent of axis indexing.
    bycell=[]
    for cell in range(12):
        pick=(X[:,:,:,0]>15+28*cell)&(X[:,:,:,0]<43+28*cell)
        assert pick.sum()==6*34*44
        bycell.append(dict(cell=cell+1,**{'pct_over_'+str(temp).replace('.','_'):100.*vol[(T>temp)&pick].sum()/vol[pick].sum()
                     for temp in [350.,370.,373.15,375.,378.,380.]}))
    for t in [350.,370.,373.15,375.,378.,380.]:
        avg=np.mean([j['pct_over_'+str(t).replace('.','_')] for j in bycell])
        assert abs(avg-100.*hot[levels.index(t)]['fraction'])<1e-8
    write(V/('interior_'+rep+'.json'),dict(threshold=hot,cutaway=cut))
    table(V/('regions_'+rep+'.csv'),[dict(threshold_K=row['parameter'],percent=100.*row['fraction'],
           volume_cm3=row['volume']*.001,mean_K=row['mean'],count=row['count']) for row in hot])
    table(V/('cell_regions_'+rep+'.csv'),bycell)
    return dict(threshold=hot,cutaway=cut)


def exported():
    # Read the final released browser data, not a second view of the CFF arrays.
    p=ROOT/'review/site'
    meta=json.loads(re.search(r'<script type="application/json" id="dataset">(.+?)</script>',(p/'index.html').read_text(encoding='utf8'))[1])
    entry=meta['external']['solid']
    raw=gzip.decompress((p/entry['url']).read_bytes())
    assert hashlib.sha256(raw).hexdigest()==entry['sha256']
    val=np.frombuffer(raw,dtype='<f8')
    assert np.unravel_index(val.argmax(),(44,34,72))[0]==meta['hottest'][0]
    F.mkdir(parents=True,exist_ok=True)
    (F/'interior_field.f64').write_bytes(raw)
    write(F/'interior_axes.json',meta['axes'])


if __name__=='__main__':
    a,b=inspect('a'),inspect('b')
    assert a==b
    write(V/'interior_ui.json',a)
    exported()
    print(len(a['threshold']),'temperature levels and',len(a['cutaway']),'solid cuts')
    print('373.15 K',a['threshold'][10])
