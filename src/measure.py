"""Direct, signed finite-volume flux reports and weighted solution statistics."""
from model import ABC,exposed_zones

def metrics(s,cfg,ins,outs,full=True):
    r=s.results.report
    vol=r.volume_integrals
    surf=r.surface_integrals
    flow=r.fluxes
    ports=ins+outs
    fluid=['coolant-'+k for k in ABC]
    pipes=['pipe-'+k for k in ABC]
    zones=['cells','aluminium','cap']+fluid
    fins=bool(cfg.get('positions'))
    if fins:
        zones.append('spreaders')
    EXT=exposed_zones(cfg)
    contact=s.setup.mesh_interfaces.interface.get_object_names()[0]
    vals={}
    vals['mass']=flow.get_mass_flow(zones=ports)
    vals['heat']=flow.get_heat_transfer(zones=ports+EXT)
    vals['pressure']=surf.get_area_weighted_avg(surface_names=ports,report_of='pressure')
    vals['port_temp']=surf.get_mass_weighted_avg(surface_names=ports,report_of='temperature')
    vals['temp_max']=vol.get_maximum(cell_zones=zones,cell_function='temperature')
    vals['vmax']=vol.get_maximum(cell_zones=fluid,cell_function='velocity-magnitude')
    if full:
        vals['pipe_Q']=flow.get_heat_transfer(zones=pipes)
        vals['contact_Q']=flow.get_heat_transfer(zones=['cell-base','cell-base-shadow'])
        vals['join_Q']=flow.get_heat_transfer(zones=[contact,contact+'-shadow'])
        if fins:
            vals['fin_Q']=flow.get_heat_transfer(zones=['fin-foot','fin-foot-shadow','cell-fin','cell-fin-shadow'])
        vals['total_pressure']=surf.get_mass_weighted_avg(surface_names=ports,report_of='total-pressure')
        vals['temp_min']=vol.get_minimum(cell_zones=zones,cell_function='temperature')
        vals['temp_mean']=vol.get_volume_average(cell_zones=zones,cell_function='temperature')
        exposed=EXT+['cell-base']
        vals['solid_surface_T']=surf.get_area_weighted_avg(surface_names=exposed+pipes,report_of='temperature')
        vals['area']=surf.get_area(surface_names=ports+exposed+pipes)
        vals['volume']=vol.get_volume(cell_zones=zones)
        if cfg.get('model','sst')=='sst':
            vals['yplus']=surf.get_area_weighted_avg(surface_names=pipes,report_of='y-plus')
            vals['yplus_max']=surf.get_facet_max(surface_names=pipes,report_of='y-plus')
    vals['inlets']=ins
    vals['outlets']=outs
    return vals

def field_export(s,save,name):
    # Request an independent cell-centred export, preserving the native CFF files.
    export=s.file.export.ascii
    choices=list(export.cell_func_domain.allowed_values())
    save('available_fields',choices)
    order=['cell-id','cell-zone','cell-zone-id','cell-volume','orthogonal-quality','cell-equiangle-skew',
           'pressure','total-pressure','temperature','velocity-magnitude','x-velocity','y-velocity','z-velocity',
           'turb-kinetic-energy','viscosity-turb','wall-distance','turb-viscosity-ratio']
    fields=[k for k in order if k in choices]
    assert all(k in fields for k in ['pressure','temperature','x-velocity','y-velocity','z-velocity'])
    export(file_name=name,surface_name_list=[],delimiter='comma',cell_func_domain=fields,location='cell-center')
