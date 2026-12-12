"""Package the two independently computed discrete layout studies for the interactive atlas."""
from pathlib import Path
import sys, json, csv, math, hashlib
import numpy as np
from geometry import ROOT

S=ROOT/'results'/'screen'
DEST=ROOT/'viewer'
W=ROOT/'work'/'atlas'
V=ROOT/'results'/'verification'
KEYS=['peak','mean','spread','Qbase','ext']


def read_table(name):
    with (S/name).open(encoding='utf8') as f:
        return list(csv.DictReader(f))


def load():
    if not S.is_dir() and (ROOT/'data/screen').is_dir():
        raise RuntimeError('Run both independent placement screens first, or use the distributed layout database.')
    batches=[]
    for primary,independent,total in [('level2.csv','independent2.csv',6),('counts_high.csv','sparse_counts_high.csv',24)]:
        a=read_table(primary)
        b={r['positions']:r for r in read_table(independent)}
        assert len(a)==len(b)==(462 if total==6 else 1024)
        for n in ([6] if total==6 else range(6,12)):
            records=[]
            for row in a:
                places=[int(x) for x in row['positions'].split('-')]
                if len(places)!=n:continue
                q=b[row['positions']]
                vals={k:float(row[k]) for k in KEYS}
                assert max(abs(v-float(q[k])) for k,v in vals.items())<1e-6
                assert abs(vals['Qbase']+vals['ext']-137.24928)<1e-6
                assert places==sorted(set(places)) and 1<=min(places)<=max(places)<=11
                records.append(dict(gaps=places,**vals))
            assert len(records)==math.comb(11,n)
            order=[(round(r['peak'],7),round(r['spread'],7),'-'.join(map(str,r['gaps']))) for r in records]
            assert order==sorted(order)
            unique={tuple(r['gaps']):r for r in records}
            for gaps,row in unique.items():
                reflection=unique[tuple(12-j for j in reversed(gaps))]
                assert max(abs(row[k]-reflection[k]) for k in KEYS)<1e-7
            batches.append(dict(count=n,budget=total,mm=total/n,choices=records))
    return batches


def make():
    batches=load()
    W.mkdir(parents=True,exist_ok=True)
    path=DEST/'layouts.json'
    path.write_text(json.dumps(batches,separators=(',',':'),allow_nan=False)+'\n',encoding='utf-8')
    print(len(batches),'fixed-count sets,',sum(len(a['choices']) for a in batches),'records')


def verify():
    # The two Python methods and the client-side solver use different matrix structures.
    from design import screen
    from recheck_screen import graph
    batches=load()
    rows=[]
    extrema=[]
    sample=W/'client-fields.f64'
    with sample.open('rb') as f:
        for a in batches:
            width=a['mm']/1000.
            count=a['count']
            for index,c in enumerate(a['choices']):
                ids=c['gaps']
                raw=np.fromfile(f,dtype='<f8',count=(96+count)*48).reshape(96+count,48).T
                fv=screen(ids,8,48,thick=width)
                metrics,other=graph(ids,8,48,[width]*count)
                errors=[np.max(abs(p-q)) for p,q in ((raw,fv['T']),(raw,other),(other,fv['T']))]
                assert max(errors)<1.e-7,(ids,errors)
                assert max(abs(fv[k]-c[k]) for k in KEYS)<1e-7
                assert max(abs(metrics[k]-c[k]) for k in KEYS)<1e-7
                assert raw.min()>295. and raw.max()<340.
                rows.append([a['budget'],count,index+1,'-'.join(map(str,ids)),*errors,raw.min(),raw.max()])
            print(count,a['budget'],len(rows),'checked',flush=True)
        assert not f.read(1)
    assert len(rows)==1486
    V.mkdir(exist_ok=True,parents=True)
    with (V/'layout_field_errors.csv').open('w',newline='') as f:
        wr=csv.writer(f)
        wr.writerow(['budget_mm','sheets','case','gaps','client_vs_sparse','client_vs_band','sparse_vs_band','min_K','max_K'])
        wr.writerows(rows)
    a=np.asarray([r[4:] for r in rows])
    info={'layouts':len(rows),'max_difference_K':float(a[:,:3].max()),'min_K':float(a[:,3].min()),
          'max_K':float(a[:,4].max()),'unknowns':sum((96+r[1])*48 for r in rows),
          'source':hashlib.sha256((DEST/'conduction.js').read_bytes()).hexdigest(),
          'data':hashlib.sha256((DEST/'layouts.json').read_bytes()).hexdigest()}
    (V/'layout_fields.json').write_text(json.dumps(info,indent=2))
    print(info)


if __name__=='__main__':
    if '--verify' in sys.argv:verify()
    else:make()
