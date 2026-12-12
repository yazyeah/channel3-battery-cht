"""Captions for the directly exported, original Fluent frames and their saved views."""
GROUPS = [
 ('Assembly and mesh',[
 ('assembly','Temperature of the complete module'),
 ('stack-mesh','Exterior surface mesh and outlet openings'),
 ('pipe-close','Wetted surfaces around the return bends'),
 ('bend-mesh','Mesh at the bore centre plane'),
 ('throat-mesh','Outlet mesh at y = −78.8 mm'),
 ('combined-mesh','Plate and lower cells at x = 181 mm')]),
 ('Flow',[
 ('speed-path','Inlet-rake pathlines coloured by speed'),
 ('coolant-speed','Speed at z = −7.5 mm'),
 ('speed-upper','Speed at z = −4.5 mm'),
 ('speed-near','Speed at the final bends and exits'),
 ('speed-return','Speed around the remote returns'),
 ('exit-speed','Speed on the three outlets'),
 ('pressure','Gauge pressure at z = −7.5 mm'),
 ('pressure-return','Gauge pressure around the remote returns'),
 ('pressure-surface','Wall gauge pressure'),
 ('wall-y','Dimensionless wall distance'),
 ('wall-shear','Wall shear stress')]),
 ('Coolant',[
 ('heat-path','Inlet-rake pathlines coloured by temperature'),
 ('temperature-mid','Liquid at z = −7.5 mm'),
 ('temperature-upper','Liquid at z = −4.5 mm'),
 ('temperature-lower','Liquid at z = −10.5 mm'),
 ('temperature-near','Liquid around the final turns'),
 ('temperature-return','Liquid around the remote returns'),
 ('exit-t','Temperature on the three outlets'),
 ('wall-t','Temperature at the wetted walls'),
 ('wall-q','Heat flux into the liquid')]),
 ('Plate',[
 ('plate-through','Metal and liquid at z = −7.5 mm'),
 ('inside-plate','Aluminium at z = −7.5 mm'),
 ('plate-t','Aluminium at z = −1 mm'),
 ('plate-cover','Upper plate surface and cell contacts'),
 ('plate-lower','Underside at z = −15 mm'),
 ('plate-inlet','Metal and liquid at x = 183 mm'),
 ('plate-return','Metal and liquid at x = 298 mm'),
 ('plate-bore','Return legs at x = 183 mm'),
 ('cuts-plate','Plate at x = 40, 110, 180, 250 and 320 mm')]),
 ('Cells',[
 ('cuts-stack','Stack at x = 29, 99, 185, 267 and 337 mm'),
 ('cell-vertical','Mid-width vertical section at y = 0'),
 ('cell-y39','Vertical section at y = 39 mm'),
 ('cell-ym39','Vertical section at y = −39 mm'),
 ('cell-y68','Vertical section at y = 68 mm'),
 ('cell-x29','Transverse section at x = 29 mm'),
 ('cell-x185','Transverse section at x = 185 mm'),
 ('cell-x337','Transverse section at x = 337 mm'),
 ('bottom-t','Temperature at the cell bases'),
 ('bottom-q','Heat flux into the cells at the base'),
 ('layer-5','Horizontal cut at z = 5 mm'),
 ('layer-57p5','Horizontal cut at z = 57.5 mm'),
 ('layer-92','Horizontal cut at z = 92 mm'),
 ('cell-hot','Internal temperature at z = 92 mm, local scale'),
 ('cell-surface','Top surface at z = 115 mm')])]
UNITS={'velocity-magnitude':'m/s','temperature':'K','pressure':'Pa','wall-temperature':'K',
       'heat-flux':'W/m²','wall-shear':'Pa','y-plus':'dimensionless'}
def catalogue(meta):
    names=[n for grp,pairs in GROUPS for n,word in pairs]
    assert len(names)==len(set(names))==len(meta) and set(names)==set(meta)
    entries=[]
    for group,items in GROUPS:
        for k,caption in items:
            obj=meta[k]['object']
            info=''
            if meta[k]['legend']:
                scale=obj['range_options']
                info=f"{scale['minimum']:g} to {scale['maximum']:g} {UNITS[obj['field']]}"
            entries.append(dict(key=k,title=caption,group=group,field=obj.get('field','mesh'),limits=info,
                      name=obj['name'],view='view-'+k,pixels=' × '.join(map(str,meta[k]['actual_pixels']))))
    return entries
