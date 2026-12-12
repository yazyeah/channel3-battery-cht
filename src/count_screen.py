"""At fixed 24 mm added width, test all subsets with 6 through 11 identical aluminium inserts."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
from itertools import combinations
from math import comb
import numpy as np
from pathlib import Path
from audit import ROOT,write,table
from design import screen
from recheck_screen import graph

def evaluate(nx,nz,tag):
    dest=ROOT/'results'/'screen'
    dest.mkdir(parents=True,exist_ok=True)
    rows=[];top=[];independent=[]
    for n in range(6,12):
        width=.024/n
        rr=[]
        for v in combinations(range(1,12),n):
            a=screen(v,nx,nz,thick=width)
            b,T=graph(v,nx,nz,[width]*n)
            delta=float(np.max(np.abs(T-a['T'])))
            assert delta<1.e-7
            for key in b:assert abs(a[key]-b[key])<1.e-7
            assert np.isclose(sum([width]*n),.024)
            row=dict(n=n,width_mm=1000*width,positions='-'.join(map(str,v)),**b,independent_field_delta=delta)
            rr.append(row)
            independent.append(dict(n=n,width_mm=1000*width,positions=row['positions'],
                                    **{key:a[key] for key in b},independent_field_delta=delta))
        assert len(rr)==comb(11,n)
        rr.sort(key=lambda r:(round(r['peak'],7),round(r['spread'],7),r['positions']))
        i=rr[0].copy()
        i.update(count=len(rr),worst_peak=rr[-1]['peak'],least_spread=min(r['spread'] for r in rr),minimum_mean=min(r['mean'] for r in rr))
        print(tag,n,len(rr),i['positions'],i['peak'],i['spread'],flush=True)
        rows+=rr
        top.append(i)
    assert len(rows)==sum(comb(11,i) for i in range(6,12))==1024
    table(dest/f'counts_{tag}.csv',rows)
    table(dest/f'sparse_counts_{tag}.csv',independent)
    table(dest/f'best_counts_{tag}.csv',top)
    return top,rows
def run():
    a,ra=evaluate(4,24,'low')
    b,rb=evaluate(8,48,'high')
    ra={q['positions']:q for q in ra}
    db=[abs(q['peak']-ra[q['positions']]['peak']) for q in rb]
    best1=min(a,key=lambda r:r['peak'])
    best2=min(b,key=lambda r:r['peak'])
    write(ROOT/'results/screen/count_summary.json',dict(cases=len(db),max_size_effect_K=max(db),
        top_coarse=best1,top_fine=best2,best_same=best1['positions']==best2['positions'],
        identical_mass_kg=.024*.115*.148*2698.))
if __name__=='__main__':run()
