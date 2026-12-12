"""Confirm the stored Fluent camera geometry, contour dependencies and rendered fields."""
from pathlib import Path
import re,json,sys
import numpy as np
from PIL import Image
from audit import ROOT,readj,write,table,sha
from native_plates import rgb
from model import fin_width
def check(source):
    work=ROOT/'work'/source
    cfg=readj(work/'config.json')
    run=cfg['source']
    md=readj(work/'native_images.json')
    sf=readj(work/'native_surfaces.json')
    reload_path=ROOT/'work'/source.replace('native_','reload_',1)
    if reload_path!=work and (reload_path/'scene_report.json').is_file():
        meta=readj(reload_path/'scene_report.json')
        assert readj(reload_path/'done.json')['ok'] and meta['source']==source
        assert max(readj(reload_path/'loaded_diff.json').values())<5.e-5
    else:meta=readj(work/'scene_report.json')
    dif=readj(work/'loaded_diff.json')
    done=readj(work/'done.json')
    assert done['ok'] and not readj(work/'native_failures.json')
    assert max(dif.values())<5e-5
    if cfg.get('names'):assert set(md)==set(cfg['names'])
    fr=readj(ROOT/'results'/run/'summary.json')
    assert fr['tests_failed']==0
    raw=(work/'section-views.vw').read_text()
    if reload_path!=work and (reload_path/'loaded-views.vw').is_file():
        assert (reload_path/'loaded-views.vw').read_text()==raw
    rx=r'\(view-(\S+) \(\(([^()]*)\) \(([^()]*)\) \(([^()]*)\)\s+(\S+)\s+(\S+)\s+"orthographic"\)'
    camera={key:tuple(np.fromstring(q,sep=' ') for q in [p,t,u])+((float(x),float(y)),)
           for key,p,t,u,x,y in re.findall(rx,raw)}
    rows=[]
    assert camera.keys()==md.keys(),(set(camera)^set(md))
    for name,entry in md.items():
        ob=meta['objects'][name]
        p,t,u,dim=camera[name]
        cam=entry['camera']
        direction=p-t
        direction=direction/np.linalg.norm(direction)
        target=np.array(cam['up'],float)
        actual=target-np.dot(direction,target)*direction
        actual/=np.linalg.norm(actual)
        row=dict(name=name,objects=ob['matches'],delta_dir=np.linalg.norm(u-actual),
                 delta_target_m=np.linalg.norm(t-cam['target']),delta_position_m=np.linalg.norm(p-cam['position']),
                 delta_frame_m=max(abs(dim[0]-cam['width_m']),abs(dim[1]-cam['height_m'])))
        fn=work/(name+'.png')
        row['raw_ok']=fn.is_file() and sha(fn)==entry['sha256']
        if entry.get('field_only'):
            pic=work/'field'/(name+'.png')
            row['raw_ok']=row['raw_ok'] and sha(pic)==entry['field_only']['sha256']
        else:pic=fn
        img=rgb(pic)
        row['area_coloured']=float((np.min(img,axis=-1)<245).mean())
        row['ok']=bool(max(row['delta_dir'],row['delta_target_m'],row['delta_position_m'],row['delta_frame_m'])<2e-6
                       and row['objects'] and row['raw_ok'] and row['area_coloured']>.008)
        rows.append(row)
    table(work/'camera_checks.csv',rows)
    sections=[]
    bounds=[]
    for k,entry in md.items():
        obj=entry['object']
        if not obj['name'].startswith('field-'):continue
        qty=obj['field']+('/vertex' if obj.get('node_values') else '/facet')
        z=meta['ranges'][qty]
        a=min(z['minimum'][region] for region in entry['zones'])
        b=max(z['maximum'][region] for region in entry['zones'])
        lo,hi=(obj['range_options'][x] for x in ('minimum','maximum'))
        bounds.append(dict(frame=k,field=qty,lower=lo,upper=hi,seen_min=a,seen_max=b,
                           under_or_over=bool(a<lo-5.e-5 or b>hi+5.e-5)))
    if bounds:
        table(work/'contour_limits.csv',bounds)
        print('Outside key',[(i['frame'],i['seen_min'],i['seen_max']) for i in bounds if i['under_or_over']])
    tree=None
    for name,info in sf.items():
        if not name.startswith('slice-') or name not in meta['areas']:continue
        if 'field' in info:
            var=info['field']
            expected=info['iso_values'][0]
        else:
            xy=next(u for u in 'xyz' if u in info)
            var=xy+'-coordinate'
            expected=info[xy]
        actual=meta['surface_states'][name]
        if 'field' in info:
            assert actual['field']==var and np.isclose(actual['iso_values'][0],expected)
            assert set(info['zones'])==set(actual['zones'])
        else:assert actual['method']==info['method'] and np.isclose(actual[xy],expected)
        obs_min=meta['vertices'][var]['minimum'][name]
        obs_max=meta['vertices'][var]['maximum'][name]
        exported=reload_path/(name+'.csv')
        direct,vertices=0.,0
        snapped=0
        node_distance=0.
        if exported.is_file():
            import pandas as pd
            df=pd.read_csv(exported,skipinitialspace=True)
            delta=np.abs(df[var].to_numpy()-expected)
            direct=np.max(delta)
            vertices=len(df)
            assert vertices>3 and np.isfinite(df['temperature']).all()
            # Near a coincident mesh vertex, Fluent can reuse the vertex to avoid tiny facets.
            # Qualify this exception only by a direct match to a saved grid node (sub-micron snap).
            mask=delta>2.e-7
            if np.any(mask):
                from scipy.spatial import cKDTree
                from cff import Pair
                if tree is None:
                    with Pair(work/'Channel3.cas.h5') as case:tree=cKDTree(case.nodes)
                xyz=df.loc[mask,[k+'-coordinate' for k in 'xyz']].to_numpy()
                snapped=len(xyz)
                node_distance=tree.query(xyz)[0].max()
                assert node_distance<1.e-10 and direct<1.e-6
        area=meta['areas'][name]
        err=max(abs(obs_min-expected),abs(obs_max-expected),direct)
        target=area
        if name.startswith('slice-stack'):target=(.336+fin_width(cfg))*.148
        if name.startswith('slice-all-z'):target=.366*.158
        if name.startswith('slice-all-x'):target=.115*.148+.158*.015
        if name.startswith('slice-all-y'):
            target=.366*.015
            if abs(expected)<.074:
                target+=(.336+fin_width(cfg))*.115
        if name.startswith('slice-platefluid-x'):target=.158*.015
        on_plane=err<2.e-7 or (snapped>0 and node_distance<1.e-10 and err<1.e-6)
        sections.append(dict(section=name,area=area,reference_area=target,coordinate=var,expected=expected,
                  minimum=obs_min,maximum=obs_max,error_m=err,exported_nodes=vertices,direct_error_m=direct,
                  grid_vertices_reused=snapped,snap_target_error_m=node_distance,
                  temp_min=meta['vertices']['temperature']['minimum'][name],
                  temp_max=meta['vertices']['temperature']['maximum'][name],
                  passed=bool(on_plane and area>1.e-8 and abs(area-target)<5.e-7)))
    if sections:table(work/'section_checks.csv',sections)
    wall=readj(ROOT/'results'/run/'wall_stats.json')
    wrows=[]
    if 'heat-flux' in meta:
        for br in wall:
            n='pipe-'+br['branch'].lower()
            if n not in meta['heat-flux']['mean']:continue
            for quantity,stat,key in [('heat-flux','mean','mean_flux_W_m2'),('heat-flux','maximum','peak_flux_W_m2'),
                ('wall-shear','mean','mean_shear_Pa'),('wall-shear','maximum','peak_shear_Pa'),
                ('wall-temperature','minimum','inner_wall_min_K'),('wall-temperature','maximum','inner_wall_max_K')]:
                val=meta[quantity][stat][n]
                ref=br[key]
                wrows.append(dict(branch=n,quantity=quantity,statistic=stat,reported=val,cff=ref,delta=abs(val-ref),
                                  passed=bool(np.isclose(val,ref,atol=5.e-7,rtol=2.e-6))))
        if wrows:table(work/'wall_checks.csv',wrows)
    paths=re.findall(r'number tracked = (\d+), escaped = (\d+)',(work/'process.log').read_text(errors='ignore'))
    pathOK=not any(k.startswith('trace-') for k in (v['object']['name'] for v in md.values())) or (len(paths)>0 and all(i==j for i,j in paths))
    summary=dict(source=run,job=source,frames=len(rows),cuts=len(sections),wall_stats=len(wrows),
               camera_issues=[r['name'] for r in rows if not r['ok']],
               section_issues=[r['section'] for r in sections if not r['passed']],
               wall_issues=[str(r) for r in wrows if not r['passed']],
               pathlines=paths,all_escape=pathOK,max_reload_abs=max(dif.values()))
    write(work/'native_verification.json',summary)
    print(summary)
    assert not any(summary[k] for k in ('camera_issues','section_issues','wall_issues')) and pathOK
    return summary
def paired(source,other):
    a=ROOT/'work'/source
    b=ROOT/'work'/other
    md,md2=[readj(d/'native_images.json') for d in (a,b)]
    assert set(md)==set(md2)
    rows=[]
    for k,v in md.items():
        assert md2[k]['camera']==v['camera'] and md2[k]['zones']==v['zones']
        for folder in ['','field'] if 'field_only' in v else ['']:
            pa=a/folder/(k+'.png')
            pb=b/folder/(k+'.png')
            va=rgb(pa);vb=rgb(pb)
            err=np.max(abs(va.astype(np.int16)-vb),axis=-1)
            rows.append(dict(frame=k,source=folder or 'raw',pixels=int(err.size),diff_pixels=int((err!=0).sum()),
                             max_delta=int(err.max()),mean_delta=float(err.mean()),delta_over_8=int((err>8).sum()),
                             sha_a=sha(pa),sha_b=sha(pb)))
    path=ROOT/'results'/'paired'/readj(a/'config.json')['source'][:-2]
    path.mkdir(parents=True,exist_ok=True)
    name='fluent_images.csv' if source=='native_fine_a' else source[:-2]+'_images.csv'
    table(path/name,rows)
    print('match',sum(i['max_delta']==0 for i in rows),'of',len(rows),'images')
    print('largest raster differences',[(r['frame'],r['diff_pixels'],r['max_delta']) for r in sorted(rows,key=lambda x:-x['diff_pixels'])[:6]])
    return rows
if __name__=='__main__':
    for source in sys.argv[1:]:check(source)
    if len(sys.argv)==3:paired(*sys.argv[1:])

