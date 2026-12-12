"""Check a second, graphics-enabled CFF pair against the original native solution by physical location."""
import sys,json,os
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from audit import ROOT,write,readj,sha,table
from cff import Pair

def order(p,q):
    assert p.shape==q.shape
    if np.array_equal(p,q):return np.arange(len(p)),0.
    dist,ix=cKDTree(q).query(p)
    assert len(np.unique(ix))==len(ix) and dist.max()<1.e-10
    return ix,dist.max()

def check(original,presentation):
    origin=ROOT/'work'/original
    out=ROOT/'work'/presentation
    assert readj(out/'config.json')['source']==original
    rows=[]
    def compare(where,label,name,d0,d1,perm,er):
        diff=np.abs(d0-d1[perm])
        mag=max(abs(d0).max(),abs(d1).max())
        rows.append(dict(entity=where,zone=label,field=name,count=len(d0),location_diff_m=er,
                 max_mag=mag,abs_error=diff.max(),rel_l_inf=diff.max()/(mag+1.e-15),
                 exact=bool(np.array_equal(d0,d1[perm])),passed=bool(diff.max()<=max(2.e-10,mag*1.e-9))))
    with Pair(origin/'Channel3.cas.h5') as a,Pair(out/'Channel3.cas.h5') as b:
        assert a.nc==b.nc and a.nf==b.nf and a.ct.keys()==b.ct.keys() and a.ft.keys()==b.ft.keys()
        x,y=a.vertex_centres(),b.vertex_centres()
        for k,v in a.ct.items():
            w=b.ct[k]
            u,ds=order(x[v['start']:v['stop']],y[w['start']:w['stop']])
            fields=['T']
            if k.startswith('coolant'):
                fields.extend(['U','V','W','P','MU_LAM','DENSITY'])
                if 'SV_K' in a.sol['cells']:fields.extend(['K','O','MU_T'])
            for n in fields:
                compare('cell',k,n,a.cell(n,k),b.cell(n,k),u,ds)
        for k in a.ft:
            if k.startswith(('inside-','contact:')) or k in ('deck','foot'):continue
            x0,z0,_=a.surface(k)
            x1,z1,_=b.surface(k)
            u,ds=order(x0,x1)
            compare('face',k,'area',z0,z1,u,ds)
            fields=['T','HEAT_FLUX']
            if k.startswith(('inlet-','outlet-')):fields+=['P','FLUX']
            if k.startswith('pipe-') and 'shadow' not in k:
                fields.append('WALL_SHEAR')
                if 'SV_WALL_YPLUS_UTAU' in a.sol['faces']:fields+=['WALL_YPLUS_UTAU']
            for name in fields:
                compare('face',k,name,a.face(name,k),b.face(name,k),u,ds)
    table(out/'saved_fields.csv',rows)
    result=dict(source=original,presentation=presentation,groups=len(rows),exact=sum(r['exact'] for r in rows),
                max_abs_error=max(row['abs_error'] for row in rows),failed=[r for r in rows if not r['passed']],
                case_sha256=sha(out/'Channel3.cas.h5'),data_sha256=sha(out/'Channel3.dat.h5'))
    write(out/'saved_fields.json',result)
    print('saved CFF',result,flush=True)
    assert not result['failed']

if __name__=='__main__':
    for folder in sys.argv[1:]:
        check(readj(ROOT/'work'/folder/'config.json')['source'],folder)

