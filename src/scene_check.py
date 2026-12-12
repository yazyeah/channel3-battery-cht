"""Read back displayed surface names and physical extents in a new Cortex transaction."""
from pathlib import Path
import json,os,sys,traceback
def verify_graphics():
    from flapi.flproxy import Proxy
    from flapi.generated.solver.settings_252 import root
    ref=root()
    ref.set_flproxy(Proxy)
    here=Path.cwd()
    cfg=json.loads((here/'config.json').read_text())
    path=Path(cfg['case_file']).parent if cfg['plots']==['reload'] else here
    if not (path/'native_images.json').exists():return
    frames=json.loads((path/'native_images.json').read_text())
    stored=json.loads((path/'native_surfaces.json').read_text())
    R=ref.results.report.surface_integrals
    requested=set()
    original={}
    for key,data in frames.items():
        name=data['object']['name']
        graphics=ref.results.graphics
        if name.startswith('trace-'):
            obj=graphics.pathline[name]
            f='release_from_surfaces'
        else:
            obj=graphics.contour[name] if name.startswith('field-') else graphics.mesh[name]
            f='surfaces_list'
            requested.update(data['zones'])
        actual=obj.get_state()
        original[key]=dict(requested=data['zones'],known=actual.get(f),field=actual.get('field'),
                            matches=set(data['zones'])==set(actual.get(f,[])) and
                                    data['object'].get('field')==actual.get('field'))
    report=dict(objects=original,source=path.name)
    found={}
    for part in ['plane_surface','iso_surface','rake_surface']:
        grp=getattr(ref.results.surfaces,part)
        for k in grp.get_object_names():
            if k in stored:found[k]=grp[k].get_state()
    report['surface_states']=found
    (here/'scene_report.json').write_text(json.dumps(report,indent=2))
    names=sorted(requested)
    if not names:return
    report['areas']=R.get_area(surface_names=names)
    for field in ['x-coordinate','y-coordinate','z-coordinate','temperature']:
        report[field]=dict(mean=R.get_area_weighted_avg(surface_names=names,report_of=field),
                  minimum=R.get_facet_min(surface_names=names,report_of=field),
                  maximum=R.get_facet_max(surface_names=names,report_of=field))
    wall=[n for n in names if n.startswith('pipe-')]
    if wall:
        for field in ['wall-temperature','heat-flux','wall-shear']:
            report[field]=dict(mean=R.get_area_weighted_avg(surface_names=wall,report_of=field),
                 minimum=R.get_facet_min(surface_names=wall,report_of=field),
                 maximum=R.get_facet_max(surface_names=wall,report_of=field))
    (here/'scene_report.json').write_text(json.dumps(report,indent=2))
    cuts=sorted([n for n in names if n.startswith('slice-')])
    # Facet reports sample the underlying cell. Vertex coordinates live on the geometric cut.
    if cuts:
        report['vertices']={}
        for field in ['x-coordinate','y-coordinate','z-coordinate','temperature']:
            report['vertices'][field]=dict(minimum=R.get_vertex_min(surface_names=cuts,report_of=field),
                                           maximum=R.get_vertex_max(surface_names=cuts,report_of=field))
            (here/'scene_report.json').write_text(json.dumps(report,indent=2))
    groups={}
    for key,data in frames.items():
        obj=data['object']
        if obj['name'].startswith('field-'):
            group=(obj['field'],'vertex' if obj.get('node_values') else 'facet')
            groups.setdefault(group,set()).update(data['zones'])
    report['ranges']={}
    for (field,method),region in groups.items():
        try:
            report['ranges'][field+'/'+method]=dict(
                minimum=getattr(R,'get_'+method+'_min')(surface_names=sorted(region),report_of=field),
                maximum=getattr(R,'get_'+method+'_max')(surface_names=sorted(region),report_of=field))
        except Exception:
            report['ranges'][field+'/'+method]=dict(error=traceback.format_exc())
    (here/'scene_report.json').write_text(json.dumps(report,indent=2))
    if cfg['plots']==['reload']:
        try:
            fn=(here/'loaded-views.vw').as_posix()
            ref.results.graphics.views.write_views(file_name=fn,view_list=['view-'+k for k in frames])
        except Exception:
            (here/'view_issue.log').write_text(traceback.format_exc())
        f=ref.file.export.ascii
        for n in cuts:
            f(file_name=(here/(n+'.csv')).as_posix(),surface_name_list=[n],delimiter='comma',
              cell_func_domain=['temperature','velocity-magnitude'],location='node')
try:verify_graphics()
except Exception:
    (Path.cwd()/'scene_check_issue.log').write_text(traceback.format_exc())

