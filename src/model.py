"""Settings shared by Fluent Cortex and the local validation session, version 25.2."""
import math

EXT = ['bottom','plate-edge','cap-edge','lip','cell-end','cell-flank','cell-top']
ABC = 'abc'

def exposed_zones(cfg):
    return EXT+(['fin-top','fin-flank'] if cfg.get('positions') else [])

def sheet_widths(positions,width):
    if isinstance(width,(tuple,list)):
        assert len(positions)==len(width) and all(t>0 for t in width)
        return dict(zip(positions,width))
    return {p:width for p in positions}

def fin_width(cfg):
    return sum(sheet_widths(cfg.get('positions',[]),cfg.get('insert_width_mm',1.)).values())*.001

def scalar(s,name,expr):
    ne=s.setup.named_expressions
    if name in ne.get_object_names():
        if ne[name].definition.get_state()!=expr:
            ne[name].definition=expr
    else:
        ne[name]={'definition':expr}
    v=float(ne[name].get_value())
    assert math.isfinite(v)
    return v

def contact(s,cfg):
    mi=s.setup.mesh_interfaces
    if not mi.interface.get_object_names():
        mi.enforce_coupled_wall_between_solids=True
        mi.create_manually(name='contact',zone_list_1=['foot'],zone_list_2=['deck'],
                           matching=False,ignore_area_difference=False)
    main=mi.interface.get_object_names()[0]
    w=s.setup.boundary_conditions.wall
    assert w[main].thermal.thermal_condition.get_state()=='Coupled'
    assert w['cell-base'].thermal.thermal_condition.get_state()=='Coupled'
    for k in ABC:
        assert w['pipe-'+k].thermal.thermal_condition.get_state()=='Coupled'
    areas={}
    width=fin_width(cfg)
    queries=[('Contact','cell-base',0.336*0.148),('Exposed','lip',.366*.158-(.336+width)*.148),
             ('Deck',main,.366*.158)]
    if width:
        for k in ['cell-fin','fin-foot']:
            assert w[k].thermal.thermal_condition.get_state()=='Coupled'
        queries.extend([('Foot','fin-foot',width*.148),('CellFin','cell-fin',2*len(cfg['positions'])*.148*.115)])
    for name,fn,expected in queries:
        areas[name]=scalar(s,'Check'+name,'Area('+repr([fn])+')')
        areas[name+'Delta']=areas[name]-expected
        assert abs(areas[name]-expected)<1.e-10,(name,areas[name],expected)
    areas['CellVolume']=scalar(s,'CheckCellVolume',"Volume(['cells'])")
    assert abs(areas['CellVolume']-.336*.148*.115)<1.e-9
    return areas

def ambient(s,cfg):
    wall=s.setup.boundary_conditions.wall
    for name in exposed_zones(cfg):
        th=wall[name].thermal
        th.thermal_condition='Convection'
        th.heat_transfer_coeff.value=cfg.get('h_top' if name=='cell-top' else 'h_other',cfg.get('h',5.))
        th.free_stream_temp.value=cfg.get('ambient',300.)
    return wall

def source(s,cfg):
    z=s.setup.cell_zone_conditions.solid['cells']
    z.sources.enable=True
    heat=z.sources.terms['energy']
    heat.resize(1)
    heat[0].option='value'
    heat[0].value=cfg.get('q',24000.)
    return z.sources.get_state()

def materials(s,cfg):
    m=s.setup.materials
    if 'eg50' not in m.fluid.get_object_names():
        m.fluid['eg50']={}
    if 'lfp' not in m.solid.get_object_names():
        m.solid['lfp']={}
    cool=m.fluid['eg50']
    plate=m.solid['aluminum']
    bat=m.solid['lfp']
    bat.chemical_formula='LiFePO4'
    cool.density.value=1073.55
    cool.specific_heat.value=3281.
    cool.viscosity.value=.00208
    cool.thermal_conductivity.value=.38
    plate.density.value=2698.
    plate.specific_heat.value=921.
    plate.thermal_conductivity.value=225.94
    bat.density.value=1993.5
    bat.specific_heat.value=1405.
    k=bat.thermal_conductivity
    k.option='orthotropic'
    ort=k.orthotropic
    ort.direction_0=[1.,0.,0.]
    ort.direction_1=[0.,1.,0.]
    ort.conductivity_0.value=14.9
    ort.conductivity_1.value=14.9
    ort.conductivity_2.value=cfg.get('kz',.9)
    zones=s.setup.cell_zone_conditions
    zones.solid['cells'].general.material='lfp'
    zones.solid['aluminium'].general.material='aluminum'
    zones.solid['cap'].general.material='aluminum'
    if cfg.get('positions'):
        zones.solid['spreaders'].general.material='aluminum'
    if cfg.get('contact_thickness'):
        if 'interface-material' not in m.solid.get_object_names():
            m.solid['interface-material']={}
        # A new material may inherit the orthotropic law of the last solid.
        # A steady thin-wall interface uses only the scalar conductivity and thickness.
        coating=m.solid['interface-material']
        coating.thermal_conductivity.option='value'
        coating.thermal_conductivity.value=1.0
        assert coating.thermal_conductivity.get_state()==dict(option='value',value=1.0)
    for key in ABC:
        zones.fluid['coolant-'+key].general.material='eg50'
    return m.get_state()

def ports(s,cfg):
    b=s.setup.boundary_conditions
    us=cfg.get('velocities',[.128]*3)
    ins=[]
    outs=[]
    turb=cfg.get('model','sst')=='sst'
    for i,k in enumerate(ABC):
        inlet,outlet='inlet-'+k,'outlet-'+k
        if k in cfg.get('reverse',''):
            inlet,outlet=outlet,inlet
        assert inlet in b.velocity_inlet.get_object_names(), inlet
        assert outlet in b.pressure_outlet.get_object_names(), outlet
        iv=b.velocity_inlet[inlet]
        op=b.pressure_outlet[outlet]
        iv.momentum.velocity_specification_method='Magnitude, Normal to Boundary'
        iv.momentum.velocity_magnitude.value=us[i]
        if not cfg.get('isothermal'):iv.thermal.temperature.value=cfg.get('Tin',293.15)
        op.momentum.gauge_pressure.value=0.
        if not cfg.get('isothermal'):op.thermal.backflow_total_temperature.value=300.
        if turb:
            iv.turbulence.turbulence_specification='Intensity and Viscosity Ratio'
            iv.turbulence.turbulent_intensity=.05
            iv.turbulence.turbulent_viscosity_ratio=cfg.get('ratio',10.)
            op.turbulence.turbulence_specification='Intensity and Viscosity Ratio'
            op.turbulence.backflow_turbulent_intensity=.05
            op.turbulence.backflow_turbulent_viscosity_ratio=cfg.get('ratio',10.)
        ins.append(inlet)
        outs.append(outlet)
    return ins,outs

def methods(s,cfg):
    sl=s.solution
    flow=cfg.get('scheme','Coupled')
    sl.methods.p_v_coupling.flow_scheme=flow
    if flow=='Coupled':
        sl.methods.pseudo_time_method.formulation.coupled_solver='off'
        sl.controls.p_v_controls.flow_courant_number=cfg.get('cfl',200.)
        sl.controls.p_v_controls.explicit_pressure_under_relaxation=cfg.get('relax',.68)
        sl.controls.p_v_controls.explicit_momentum_under_relaxation=cfg.get('relax',.68)
    if not cfg.get('isothermal'):sl.controls.under_relaxation['temperature']=cfg.get('temp_relax',1.0)
    d=sl.methods.spatial_discretization
    d.gradient_scheme='least-square-cell-based'
    for key in d.discretization_scheme.get_state():
        if key in ('mom','k','omega','temperature'):
            d.discretization_scheme[key]='second-order-upwind'
        elif key=='pressure':
            d.discretization_scheme[key]='second-order'
    re=sl.monitor.residual
    re.options.plot=False
    re.options.n_save=3000
    for name in re.equations.get_object_names():
        eq=re.equations[name]
        eq.check_convergence=True
        eq.absolute_criteria=cfg.get('etol',1.e-8) if name=='energy' else cfg.get('tol',2e-7)

def setup(s,cfg,note,save):
    se=s.setup
    se.models.energy.enabled=True
    if cfg.get('model','sst')=='sst':
        se.models.viscous.model='k-omega'
        se.models.viscous.k_omega_model='sst'
    else:
        se.models.viscous.model='laminar'
    se.general.operating_conditions.operating_pressure=101325.
    save('materials',materials(s,cfg))
    note('Materials assigned')
    save('area_checks',contact(s,cfg))
    for name,t in cfg.get('contact_thickness',{}).items():
        th=se.boundary_conditions.wall[name].thermal
        assert th.thermal_condition.get_state()=='Coupled'
        th.material='interface-material'
        th.wall_thickness.value=t
        assert th.wall_thickness.value.get_state()==t
        assert th.material.get_state()=='interface-material'
    note('Contact verified')
    save('source',source(s,cfg))
    ambient(s,cfg)
    ins,outs=ports(s,cfg)
    save('boundaries',se.boundary_conditions.get_state())
    save('zone_properties',se.cell_zone_conditions.get_state())
    save('models',se.models.get_state())
    save('mesh_interfaces',se.mesh_interfaces.get_state())
    methods(s,cfg)
    save('methods',s.solution.methods.get_state())
    save('controls',s.solution.controls.get_state())
    save('residual',s.solution.monitor.residual.get_state())
    note('Boundaries and methods assigned')
    return ins,outs
