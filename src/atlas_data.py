"""Pack the two solutions independently for a single-file offline field explorer."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import sys,hashlib,json,base64,csv
import numpy as np
from audit import ROOT,readj,sha,table,write
from plates import Data,cm,BRANCHES
from cff import Pair
from closure import mid_plane
from gallery import sources
from plate_data import geometry

CHECK=ROOT/'results/verification'
FOLDER=ROOT/'work/atlas'
FOLDER.mkdir(parents=True,exist_ok=True)
def encode(x,kind,desc,limit):
    a=np.asarray(x)
    assert np.isfinite(a).all()
    encoded=a.astype(kind).tobytes(order='C')
    txt=base64.b64encode(encoded).decode('ascii')
    check=np.frombuffer(base64.b64decode(txt),dtype=kind).reshape(a.shape)
    delta=np.max(abs(check.astype(np.float64)-a))
    assert delta<=limit,(desc,delta,limit)
    return txt,dict(quantity=desc,count=a.size,max_abs_error=delta,source_min=a.min(),source_max=a.max(),
                    sha256=hashlib.sha256(encoded).hexdigest())
def surfaces(c,zone_list,wall=False):
    blocks=[]
    cols={n:[] for n in (['wt','q','shear','yp'] if wall else ['exterior'])}
    for name in zone_list:
        ctr,area,(n,ix)=c.surface(name)
        start=np.cumsum(n)-n
        assert np.all((n==3)|(n==4))
        poly=c.nodes[ix[start[:,None]+np.minimum(n[:,None]-1,np.arange(4))]]
        sort=np.lexsort((ctr[:,2].round(11),ctr[:,1].round(11),ctr[:,0].round(11)))
        blocks.append(poly[sort]*1.e3)
        if wall:
            f=c.face_values(name)
            cols['wt'].append(f['T'][sort]-293.15)
            cols['q'].append((f['Q']/area)[sort]*.001)
            cols['yp'].append(f['yp'][sort])
            cols['shear'].append((np.linalg.norm(f['shear'],axis=1)/area)[sort])
            assert abs(np.dot(cols['q'][-1],area[sort])*1.e3-f['Q'].sum())<1e-9
        else:
            cols['exterior'].append(c.face('T',name)[sort]-293.15)
    return np.concatenate(blocks),{k:np.concatenate(v) for k,v in cols.items()}
def pack(rep):
    d=Data('sst_fine_'+rep)
    native=ROOT/'work'/('native_fine_'+rep)
    assert not readj(native/'native_verification.json')['section_issues']
    catalogue_data,photos=sources(rep)
    nt=d.stats['fluid_n']
    fields={};checks=[]
    def add(key,x,tol=0.,dtype='<f8'):
        data,record=encode(x,dtype,key,0.)
        checks.append(record)
        assert key not in fields
        fields[key]=data
    p,ix,area=mid_plane(d)
    add('plan',p)
    add('planIDs',ix,0,'<u4')
    add('disc',d.uv,3.e-7)
    add('speed',d.speed,1.6e-8)
    add('p',d.p,4.e-6)
    add('t',d.T[:nt]-293.15,1.3e-7)
    plate=geometry(d,BRANCHES,add)
    profiles=[]
    station_data=list(csv.DictReader((d.path/'stations.csv').read_text().splitlines()))
    for j,k in enumerate(BRANCHES):
        s,xy,v,ids=d.slabs(k)
        items=[rec for rec in station_data if rec['branch']==k.upper()]
        assert len(s)==len(items)
        values=np.column_stack([s,xy,v,np.array([[float(r['Ucross_rms']),float(r['Twall_K']),
                float(r['Qcum_W']),float(r['cross_KE_pct'])] for r in items])])
        assert np.max(abs(values[:,0]-np.array([float(r['s_mm']) for r in items])))<1e-8
        assert abs(s[-1]-d.info['profiles'][k]['stations_mm'][-1])<1.
        profiles.append(dict(k=k.upper(),offset=int(d.offset[j]),end=d.info['profiles'][k]['stations_mm'][-1],
                        stations=values.tolist()))
    planes=[]
    with np.load(ROOT/'results/normal'/('sst_fine_'+rep)/'planes.npz') as flux:
        assert np.array_equal(flux['section'],d.uv)
        velocities=[]
        offset=0
        for key,profile in zip(BRANCHES,profiles):
            s=flux[key+'_s']
            u=flux[key+'_speed']
            area=flux[key+'_area']
            assert len(s)+1==len(profile['stations'])
            assert u.shape==(len(s),d.nf) and -.06<u.min() and u.max()<.26
            net,neg=flux[key+'_net'],flux[key+'_reverse']
            assert np.max(np.abs(1073.55*(u@area)-net))<1e-14
            assert np.max(np.abs(1073.55*(-np.minimum(u,0.)@area)-neg))<1e-14
            pct=(u<0)@area/area.sum()*100.
            cols=np.column_stack([s,flux[key+'_centre'],flux[key+'_tangent'],net,neg,pct])
            planes.append(dict(k=key.upper(),offset=offset,peak=int((neg/net).argmax()),stations=cols.tolist()))
            velocities.append(u)
            offset+=u.size
        add('normal',np.concatenate(velocities))
    sids=[int(np.argmin(abs(d.slabs('b')[0]-s))) for j,s,xy,v,ids in d.slices()]
    assert len(sids)==6
    nx,ny,nz=d.info['settings'][-3:]
    nx*=12
    cell_T=d.T[d.data['zone']==5].reshape(nz,ny,nx)
    vertices=d.mesh['nodes']
    conn=d.mesh['conn5']
    ref=vertices[conn].mean(axis=1)
    xyz=d.data['xyz'][d.data['zone']==5]
    assert np.max(abs(ref-xyz))<6.e-7
    axes=[np.unique(np.round(vertices[conn.ravel(),j],9)).tolist() for j in range(3)]
    assert [len(i)-1 for i in axes]==[nx,ny,nz]
    centres=[(np.array(q[:-1])+np.array(q[1:]))*.5 for q in axes]
    shape=xyz.reshape(nz,ny,nx,3)
    assert np.allclose(shape[:,:,:,0],centres[0][None,None,:])
    assert np.allclose(shape[:,:,:,1],centres[1][None,:,None])
    assert np.allclose(shape[:,:,:,2],centres[2][:,None,None])
    assert abs(cell_T.max()-d.stats['t_peak'])<1.e-10
    add('solid',cell_T-293.15,4.e-6)
    del xyz,conn,ref,vertices,shape
    with Pair(native/'Channel3.cas.h5') as c:
        wall,fields0=surfaces(c,['pipe-a','pipe-b','pipe-c'],True)
        add('wall',wall)
        assert abs(np.max(fields0['yp'])-d.stats['ymax'])<1.e-6
        for k,x in fields0.items():add(k,x,1.e-6)
        ext,fields1=surfaces(c,['cell-flank','cell-top','cell-end','plate-edge','lip','bottom','cap-edge'])
        add('outer',ext)
        add('exterior',fields1['exterior'],4.e-6)
        assert abs(max(c.face('T','cell-top'))-d.stats['top_T_max'])<1.e-8
        rows=[]
        for k in ['cell-flank','cell-end','cell-top','plate-edge','lip','bottom','cap-edge']:
            t=c.face('T',k)
            p=c.surface(k)[0][int(np.argmax(t))]*1000.
            assert abs(t.max()-d.wall[k+'__T'].max())<1.e-10
            rows.append(dict(surface=k,Tmin_K=t.min(),Tmax_K=t.max(),delta_peak=d.stats['t_peak']-t.max(),
                         x_mm=p[0],y_mm=p[1],z_mm=p[2]))
        table(CHECK/f'exterior_{rep}.csv',rows)
        assert abs(max(fields1['exterior'])+293.15-max(z['Tmax_K'] for z in rows))<1.e-8
    a=np.linspace(0.,1.,256)
    palettes={key:(cmap(a,bytes=True)[:,:3]).tolist() for key,cmap in [('heat',cm.batlow),('flow',cm.oslo_r),
                ('wall',cm.lajolla_r),('yp',cm.lapaz),('pressure',cm.devon_r),('flux',cm.batlow)]}
    from gauge_data import publish
    gauges=publish(add)
    from variant_fields import embed_cubes
    comparison=embed_cubes(rep,add)
    from redistribution import publish as capture_walls
    changes=capture_walls(rep,add,wall,fields0['wt'],fields0['q'])
    from operating import publish as operating_fields
    operating=operating_fields(rep,add)
    outlets=None
    if (ROOT/'results/profiles/profiles.json').exists() or (ROOT/'data/sensitivity/outlet_faces.csv.gz').is_file():
        from port_projection import publish as outlet_fields
        outlets=outlet_fields(rep,add)
    info=dict(cells=d.stats['n'],liquid=nt,per=d.nf,profiles=profiles,bend=sids,axes=axes,
              hottest=[int(i) for i in np.unravel_index(cell_T.argmax(),cell_T.shape)],
              changes=changes,operating=operating,outlets=outlets,plate=plate,comparison=comparison,gauges=gauges,planes=planes,signColours=cm.vik(a,bytes=True)[:,:3].tolist(),
              palettes=palettes,gallery=catalogue_data,metrics={k:d.stats[k] for k in
              ('t_peak','t_mean','Tmix','pdrop','vmax','mean_spread','qfluid','qgen','yplus','ymax')})
    table(CHECK/f'atlas_{rep}.csv',checks)
    for detail in catalogue_data:
        name=detail['key']
        file=photos[name]
        assert sha(file)==detail['sha256']
        fields['pic_'+name]=base64.b64encode(file.read_bytes()).decode('ascii')
    out=FOLDER/f'archive_{rep}.txt'
    with out.open('w',encoding='utf8',newline='\n') as f:
        f.write('<script type="application/json" id="dataset">')
        json.dump(info,f,separators=(',',':'),allow_nan=False,ensure_ascii=False)
        f.write('</script>\n')
        for k,value in fields.items():
            f.write('<script type="application/octet-stream" id="arr_'+k+'">'+value+'</script>\n')
    print(out.name,sha(out),out.stat().st_size,nt,len(station_data),len(ix),len(wall),len(ext),flush=True)
    d.close()
    return out
def build():
    from web_atlas import offline,site
    offline()
    site()
if __name__=='__main__':
    for action in sys.argv[1:] or ['a','b','html']:
        if action=='html':build()
        else:pack(action)
