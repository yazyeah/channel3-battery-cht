"""Check every independent run against the complete field saved in the paired run."""
import sys,csv,json
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from audit import ROOT,sha,readj,table,write

def compare(stem):
    jobs=[stem+'_a',stem+'_b']
    work=[ROOT/'work'/job for job in jobs]
    res=[ROOT/'results'/job for job in jobs]
    report=ROOT/'results'/'paired'/stem
    report.mkdir(exist_ok=True,parents=True)
    a,b=[readj(p/'summary.json') for p in res]
    assert a['tests_failed']==b['tests_failed']==0
    xa,xb=[readj(p/'config.json') for p in work]
    assert xa==xb and 'read_data' not in xa,'Pair requires the same settings and independent initialisation.'
    assert all('Hybrid initialisation complete' in (wd/'progress.txt').read_text() for wd in work)
    assert all(readj(p/'done.json')['ok'] for p in work)
    rows=[]
    def append(name,x,y,atol):
        x=np.asarray(x,dtype=float)
        y=np.asarray(y,dtype=float)
        assert x.shape==y.shape,(name,x.shape,y.shape)
        d=np.abs(x-y)
        n=int(d.argmax())
        assert np.isfinite(d).all(),name
        row=dict(group=name,count=int(d.size),max_abs=float(d.max()),rms=float(np.sqrt(np.mean(d*d))),
                 a_at_max=float(x.ravel()[n]),b_at_max=float(y.ravel()[n]),largest_diff_index=n,
                 exact=int(np.sum(x==y)),tolerance=atol,passes=bool(d.max()<=atol))
        rows.append(row)
        if not row['passes']:print('>>> investigate',name,row['max_abs'],'above',atol)
    fields={'xyz':1.e-8,'zone':0.,'vol':1.e-15,'T':1.e-5,'p':.0001,'vel':3.e-7,
            'oq':1.e-8,'skew':1.e-8,'mut':2e-8,'k':2e-8}
    with np.load(work[0]/'mapped.npz') as u,np.load(work[1]/'mapped.npz') as v:
        assert set(u.files)==set(v.files)
        for key,atol in fields.items():
            if key in u:append('volume/'+key,u[key],v[key],atol)
        append('volume/speed',np.linalg.norm(u['vel'],axis=1),np.linalg.norm(v['vel'],axis=1),3.e-7)
    limits={'x':1.e-11,'A':1.e-12,'T':1e-5,'Q':1.e-6,'yp':1e-5,'m':1e-10,'p':.0001,'shear':2e-6}
    with np.load(work[0]/'walls.npz') as u,np.load(work[1]/'walls.npz') as v:
        assert set(u.files)==set(v.files)
        for name in sorted(set(key.split('__')[0] for key in u)):
            key=name+'__'
            err,idx=cKDTree(v[key+'x']).query(u[key+'x'])
            assert len(np.unique(idx))==len(idx) and err.max()<1e-9
            for q,atol in limits.items():
                if key+q in u:
                    append('surface/'+name+'/'+q,u[key+q],v[key+q][idx],atol)
    # Diagnostics such as process-specific numbering and timing are immaterial.
    # Iteration count and the residual sequence are reviewed separately.
    assert set(a)==set(b)
    scales={'peak_speed_mm':.001,'hotspot_mm':.001,'power_mW':.0001,'dissipation_mW':.0001,
            'pdrop':.0001,'total_drop':.0001,'mass_rel':1e-8,'mass_rel_worst':1e-8,
            'vmax':3.e-7,'qfluid':.0001,'qcontact':.0001,'qdirect':.0001,'qfin':.0001,
            'qext':.0001,'hot_fraction':1.e-6,'qcp':.0001,'rmax':2e-7,'rmom':2e-7,
            'rcont':2e-7,'renergy':1.e-8,'stability_pressure':.0001}
    for k in a:
        if a[k] is None or k=='iterations':continue
        append('summary/'+k,a[k],b[k],scales.get(k,1e-5))
    for name in ['branches','cell_summary']:
        ra,rb=[list(csv.DictReader((p/(name+'.csv')).read_text().splitlines())) for p in res]
        assert len(ra)==len(rb)
        for col in ra[0]:
            if col=='branch' or ra[0][col]=='':
                assert [r[col] for r in ra]==[r[col] for r in rb]
                continue
            append(name+'/'+col,[r[col] for r in ra],[r[col] for r in rb],
                   scales.get(col,{'wall_flux':.005,'Q':.0001,'Qwall':.0001,'Qcp':.0001}.get(col,1e-5)))
    table(report/'differences.csv',rows)
    def get(group):return next(x['max_abs'] for x in rows if x['group']==group)
    def failures():return [x['group'] for x in rows if not x['passes']]
    exact=[r for r in rows if r['max_abs']==0.]
    summary={'study':stem,'runs':jobs,'settings':xa,'iterations':[a['iterations'],b['iterations']],
             'max_temperature_K':get('volume/T'),'max_velocity_component_m_s':get('volume/vel'),
             'max_pressure_Pa':get('volume/p'),'peak_temperature_delta_K':get('summary/t_peak'),
             'pressure_drop_delta_Pa':get('summary/pdrop'),'volume_cells':a['n'],'tests':len(rows),
             'exact_groups':len(exact),'failed_checks':failures(),'source_hashes':[readj(p/'hashes.json') for p in res]}
    write(report/'summary.json',summary)
    print({k:v for k,v in summary.items() if k not in ['source_hashes','settings']})
    assert not failures(),'Revisit results before inclusion'
    return summary

if __name__=='__main__':
    for name in sys.argv[1:]:compare(name)

