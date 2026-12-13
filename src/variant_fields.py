"""Cross-sections for the design comparison. Every number is tied to a completed 3-D case."""
from pathlib import Path
import csv, json, math
import numpy as np
from geometry import ROOT
from model import sheet_widths

RESULTS=ROOT/'results'
CASES=[
 ('sst_coarse','Reference'),
 ('fin_coarse_bank','Clustered'),
 ('fin_coarse_near','Offset'),
 ('fin_coarse_even','Alternating'),
 ('fin_coarse_thick2','Alternating'),
 ('fin_coarse_thick3','Alternating'),
 ('fin_coarse_thick4','Alternating'),
 ('fin_coarse_eight','Eight sheets'),
 ('fin_coarse_tailored1','Peak target, 6 mm'),
 ('fin_coarse_balanced1','Spread target, 6 mm'),
 ('fin_coarse_tailored4','Peak target, 24 mm'),
 ('fin_coarse_balanced4','Spread target, 24 mm'),
 ('fin_coarse_joint1','Joint target, 6 mm'),
 ('fin_coarse_joint4','Joint target, 24 mm'),
 ('sst_medium','Reference'),
 ('fin_medium_near','Offset'),
 ('fin_medium_even','Alternating'),
 ('fin_medium_thick4','Alternating'),
 ('fin_medium_eight','Eight sheets'),
 ('fin_medium_tailored1','Peak target, 6 mm'),
 ('fin_medium_balanced1','Spread target, 6 mm'),
 ('fin_medium_tailored4','Peak target, 24 mm'),
 ('fin_medium_balanced4','Spread target, 24 mm'),
 ('fin_medium_joint1','Joint target, 6 mm'),
 ('fin_medium_joint4','Joint target, 24 mm'),
 ('sst_fine','Reference'),
 ('fin_fine_even','Alternating'),
 ('fin_fine_thick4','Alternating'),
 ('fin_fine_eight','Eight sheets'),
 ('fin_fine_tailored1','Peak target, 6 mm'),
 ('fin_fine_balanced1','Spread target, 6 mm'),
 ('fin_fine_tailored4','Peak target, 24 mm'),
 ('fin_fine_balanced4','Spread target, 24 mm'),
 ('fin_fine_joint1','Joint target, 6 mm'),
 ('fin_fine_joint4','Joint target, 24 mm'),
]


def read(path):
    return json.loads(path.read_text(encoding='utf8'))


def close(x,y,tol=1e-7):
    assert abs(x-y)<tol,(x,y)


def extract(job,cube=False):
    wd=ROOT/'work'/job
    r=RESULTS/job
    stats=read(r/'summary.json')
    assert stats['tests_failed']==0 and stats['backflow_faces']==0
    cfg=read(wd/'config.json')
    p=ROOT/'work'/'mesh'/cfg['mesh']
    meta=read(p.with_suffix('.json'))
    nx,ny,nz=meta['settings'][-3:]
    gaps=cfg.get('positions',[])
    widths=sheet_widths(gaps,cfg.get('insert_width_mm',1.))
    coord=[(366.-12*28.-sum(widths.values()))/2]
    owners=[]
    for i in range(1,13):
        coord.extend(np.linspace(coord[-1],coord[-1]+28.,nx+1)[1:].tolist())
        owners.extend([i]*nx)
        if i in widths:
            coord.extend([coord[-1]+widths[i]/2,coord[-1]+widths[i]])
            owners.extend([0,0])
    close(coord[-1]+coord[0],366.)
    nxall=len(owners)
    ow=np.array(owners)
    zeta=np.linspace(0.,1.,nz+1)
    z=115.*(zeta-.38*np.sin(2*np.pi*zeta)/(2*np.pi))
    x=np.array(coord)
    y=np.linspace(-74.,74.,ny+1)
    shape=(nz,ny,nxall)
    mid=lambda a:(a[1:]+a[:-1])*.5
    volumes=np.diff(z)[:,None,None]*np.diff(y)[None,:,None]*np.diff(x)[None,None,:]*1e-9
    with np.load(wd/'mapped.npz') as field:
        xyz=field['xyz']
        zone=field['zone']
        t=field['T']
        vol=field['vol']
        all_t=np.full(shape,np.nan)
        for num,mask in [(5,ow!=0),(7,ow==0)]:
            if not np.any(mask):continue
            hit=zone==num
            xyz_subset=xyz[hit].reshape(nz,ny,-1,3)
            for j,expected in enumerate((mid(x)[mask][None,None,:],mid(y)[None,:,None],mid(z)[:,None,None])):
                assert np.max(abs(expected-xyz_subset[:,:,:,j]))<2e-6
            all_t[:,:,mask]=t[hit].reshape(nz,ny,-1)
            assert np.max(np.abs(vol[hit]-volumes[:,:,mask].ravel()))<5e-15
        assert np.isfinite(all_t).all()
    cells=np.asarray(all_t[:,:,ow>0])
    close(cells.max(),stats['t_peak'])
    close(np.average(cells,weights=volumes[:,:,ow>0]),stats['t_mean'],2e-6)
    group=list(csv.DictReader((r/'cell_summary.csv').read_text().splitlines()))
    means=[]
    for k,c in enumerate(group,1):
        sel=ow==k
        tcell=all_t[:,:,sel]
        avg=float(np.average(tcell,weights=volumes[:,:,sel]))
        close(avg,float(c['T_mean']),1.e-6)
        close(tcell.max(),float(c['T_max']))
        means.append(avg)
    close(np.ptp(means),stats['mean_spread'])
    close(stats['qfluid']+stats['qext'],stats['qgen'],1.e-5)
    mass=math.fsum(widths.values())*.001*.148*.115*2698
    close(stats.get('fin_mass',0.),mass)
    # Same y coordinate within each level. The sampled layer is immediately below y=0.
    j=ny//2-1
    assert ny%2==0 and np.isclose(y[j+1],0.)
    field=all_t[:,j,:].T.ravel()
    result=dict(level=job.split('_')[1],gaps=gaps,widths=list(widths.values()),mass=mass,
            edges=coord,owner=owners,z=z.tolist(),y=mid(y)[j],T=field.tolist(),
            peak=stats['t_peak'],spread=stats['mean_spread'],mean=stats['t_mean'],q=stats['qfluid'],
            foot=stats.get('qfin',0.),plate=stats['t_pla_max'],drop=stats['pdrop'],
            contact=stats['qcontact'],mix=stats['Tmix'],n=stats['n'],means=means)
    if cube:
        layers=np.ascontiguousarray(all_t.transpose(1,2,0),dtype='<f8')
        assert np.array_equal(layers[j].ravel(),field)
        assert np.min(layers)>294. and np.max(layers)<385.
        return result,layers
    return result


def embed_cubes(rep,add):
    """Add all y sections to the field payload. The release also supports a solver-free rebuild."""
    import gzip,hashlib
    entries=read(ROOT/'viewer/variants.json')
    folder=ROOT/'work/atlas'
    src=folder/f'stacks_{rep}.bin'
    if src.is_file():
        raw=src.read_bytes()
        expected=read(folder/'stacks.json')
        assert expected['cases']==len(entries)
        assert hashlib.sha256((ROOT/'viewer/variants.json').read_bytes()).hexdigest()==expected['index']
        assert hashlib.sha256(raw).hexdigest()==expected['sha256']
    elif (ROOT/'docs/fields/stacks.pack').is_file():
        raw=gzip.decompress((ROOT/'docs/fields/stacks.pack').read_bytes())
    else:
        return False
    y=np.frombuffer(raw,dtype='<f8')
    start=0
    for e in entries:
        assert e['offset']==start
        n=len(e['T'])
        mid=e['layers']//2-1
        assert np.array_equal(y[start+mid*n:start+(mid+1)*n],e['T'])
        start+=e['layers']*n
    assert len(y)==start
    add('stacks',y)
    return True


def main():
    import hashlib
    out=[]
    folder=ROOT/'work/atlas'
    folder.mkdir(parents=True,exist_ok=True)
    payload=[bytearray(),bytearray()]
    cases=[]
    for stem,name in CASES:
        paired=RESULTS/'paired'/stem
        if not (paired/'summary.json').is_file():continue
        info=read(paired/'summary.json')
        assert not info['failed_checks'] and info['tests']==info['exact_groups']
        (a,left),(b,right)=(extract(stem+'_'+tag,True) for tag in 'ab')
        assert a==b,stem
        assert min(a['T'])>295. and max(a['T'])<385.,stem
        assert np.array_equal(left,right)
        cases.append(dict(label=name,study=stem,layers=left.shape[0],offset=len(payload[0])//8,**a))
        payload[0].extend(left.tobytes())
        payload[1].extend(right.tobytes())
        out.append(dict(stem=stem,label=name,level=a['level'],mass_kg=a['mass'],n=a['n'],y_mm=a['y'],
                        section_size=len(a['T']),section_max_K=max(a['T']),cell_peak_K=a['peak'],
                        cell_spread_K=a['spread'],qfluid_W=a['q'],dp_Pa=a['drop']))
        print(stem,a['peak'],a['spread'],a['q'],len(a['T']),flush=True)
    with (RESULTS/'verification/atlas_sections.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=out[0].keys())
        w.writeheader();w.writerows(out)
    (ROOT/'viewer'/'variants.json').write_text(json.dumps(cases,allow_nan=False,separators=(',',':'))+'\n',encoding='utf8')


    assert payload[0] and payload[0]==payload[1]
    for rep,contents in zip('ab',payload):
        (folder/f'stacks_{rep}.bin').write_bytes(contents)
    info=dict(cases=len(cases),volumes=len(payload[0])//8,planes=sum(row['layers'] for row in cases),
              index=hashlib.sha256((ROOT/'viewer/variants.json').read_bytes()).hexdigest(),
              sha256=hashlib.sha256(payload[0]).hexdigest())
    (folder/'stacks.json').write_text(json.dumps(info,indent=2),encoding='utf8')
    print(info)


if __name__=='__main__':main()
