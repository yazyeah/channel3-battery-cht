"""Separate account of dimensions, closed-form quantities and Fluent parameter readback."""
import sys,math
from decimal import Decimal,localcontext
from audit import ROOT,readj,write,table,difference
from model import exposed_zones
import numpy as np
D=Decimal
def constants():
    out=ROOT/'results'/'verification'
    out.mkdir(parents=True,exist_ok=True)
    a=readj(ROOT/'results'/'cad_audit.json')
    # First route uses SI units, measures area from STEP void volume and total centreline length.
    L=np.array(list(a['branch_lengths_mm'].values()))*1.e-3
    v=sum(b['volume'] for b in a['solids'][1:])*1.e-9
    A=a['void_mm3']*1.e-9/L.sum()
    R=np.sqrt(A/np.pi)
    P=2*np.pi*R
    Dh=4*A/P
    u=.128
    rho,mu,k,cp=1073.55,.00208,.38,3281.
    w=3*u*A
    ref=dict(area_m2=A,perimeter_m=P,Dh_m=Dh,Re=Dh*u*rho/mu,Pr=mu*cp/k,De=(Dh*.5/.01)**.5*rho*u*Dh/mu,
             Qv_m3_s=w,Qv_L_min=w*60000,mdot_kg_s=w*rho,flow_heat_capacity=w*rho*cp,
             cell_volume=v/12,cell_heat_W=24000*v/12,qgen_W=24000*v,cell_kg_m=1993.5*v,
             ideal_outlet_K=293.15+24000*v/(w*rho*cp),resistance_ratio=14.9/.9,
             al_plate_mass_kg=a['solids'][0]['volume']*1.e-9*2698.,
             sheet_mass=6*.001*.148*.115*2698.,
             stack_footprint=v/.115,volume_void=a['void_mm3']*1.e-9,
             heat_flux_cell_W_m2=24000.*v/(.336*.148),characteristic_dT_K=24000.*.115**2/(2*.9),
             straight_Pa_A=32*mu*L[0]*u/Dh**2,straight_Pa_B=32*mu*L[1]*u/Dh**2)
    # Second route uses exact mm dimensions, decimal arithmetic and tabulated constants.
    with localcontext() as c:
        c.prec=50
        pi=D('3.1415926535897932384626433832795028841971693993751')
        A=25*pi
        d=D(10)
        w=A*128*3
        rho=D('1073.55')
        m=w*rho/D('1e9')
        v=D(148*28*115)/D('1e9')
        q=v*D(24000)
        Re=rho*D('0.128')*D('.010')/D('.00208')
        lengthA=2*(79-19-10)+2*(300-20-20)+2*(19-10)+20*pi
        lengthB=2*(79-39-10)+2*(323-40-20)+2*(39-10)+20*pi
        lengthC=2*(79-59-10)+2*(343-60-20)+2*(59-10)+20*pi
        void=A*(lengthA+lengthB+lengthC)/D('1e9')
        alt=dict(area_m2=A/D('1e6'),perimeter_m=pi/100,Dh_m=d/1000,Re=Re,Pr=D(3281)*D(208)/38000,
                 De=Re/D(2).sqrt(),Qv_m3_s=w/D('1e9'),Qv_L_min=w*60/D('1e6'),mdot_kg_s=m,
                 flow_heat_capacity=3281*m,cell_volume=v,cell_heat_W=q,qgen_W=12*q,cell_kg_m=12*v*D('1993.5'),
                 ideal_outlet_K=D('293.15')+12*q/3281/m,resistance_ratio=D(149)/9,
                 al_plate_mass_kg=(D(366*158*15)/D('1e9')-void)*2698,
                 sheet_mass=D(6*148*115*2698)/D('1e9'),stack_footprint=D(12*28*148)/D('1e6'),
                 volume_void=void,heat_flux_cell_W_m2=q*D('1e6')/(148*28),
                 characteristic_dT_K=D(2760)*D('0.115')/D('1.8'),
                 straight_Pa_A=D(64)*rho*D('.128')**2/2/Re*lengthA/d,
                 straight_Pa_B=D(64)*rho*D('.128')**2/2/Re*lengthB/d)
    rows=[]
    assert ref.keys()==alt.keys()
    for key in ref:
        difference(key,ref[key],alt[key],max(2.e-14,abs(ref[key])*2.e-10),rows)
    for i,L2 in enumerate((lengthA,lengthB,lengthC)):difference('length_mm_'+'ABC'[i],L[i]*1000,L2,1.e-8,rows)
    table(out/'constants.csv',rows)
    assert all(r['pass_check'] for r in rows)
    write(out/'physical.json',ref)
    print(ref)
    return ref

def parameters(job):
    wd=ROOT/'work'/job
    read=lambda k:readj(wd/(k+'.json'))
    cfg=read('config')
    model=read('models')
    zone=read('zone_properties')
    bc=read('boundaries')
    props=read('materials')
    sl=read('methods')
    ctrl=read('controls')
    rst=read('residual')
    res=ROOT/'results'/job
    res.mkdir(parents=True,exist_ok=True)
    rows=[]
    def check(name,x,y):
        if isinstance(y,float):ok=math.isclose(float(x),y,abs_tol=5e-13,rel_tol=1e-11)
        else:ok=x==y
        if not ok:print('>>>',name,x,y)
        rows.append(dict(item=name,observed=x,expected=y,passed=ok))
    check('energy equation',model['energy']['enabled'],True)
    check('viscous heating',model['energy']['viscous_dissipation'],False)
    check('inlet diffusion',model['energy']['inlet_diffusion'],True)
    check('radiation',model['radiation']['model'],'none')
    sst=cfg.get('model','sst')=='sst'
    check('viscous model',model['viscous']['model'],'k-omega' if sst else 'laminar')
    if sst:check('closure',model['viscous']['k_omega_model'],'sst')
    for material,rho,cp,k in [('eg50',1073.55,3281.,.38),('aluminum',2698.,921.,225.94),('lfp',1993.5,1405.,None)]:
        mat=props['fluid' if material=='eg50' else 'solid'][material]
        check(material+' density',mat['density']['value'],rho)
        check(material+' cp',mat['specific_heat']['value'],cp)
        if k:check(material+' k',mat['thermal_conductivity']['value'],k)
        if material=='eg50':check('viscosity',mat['viscosity']['value'],.00208)
        if k is None:
            cond=mat['thermal_conductivity']
            check('conductivity form',cond['option'],'orthotropic')
            group=cond['orthotropic']
            check('basis x',group['direction_0'],[1,0,0])
            check('basis y',group['direction_1'],[0,1,0])
            for i,q in enumerate([14.9,14.9,cfg.get('kz',.9)]):check('k'+'xyz'[i],group['conductivity_'+str(i)]['value'],q)
    check('cells',zone['solid']['cells']['general']['material'],'lfp')
    for al in ['aluminium','cap']+(['spreaders'] if cfg.get('positions') else []):
        check(al,zone['solid'][al]['general']['material'],'aluminum')
    src=zone['solid']['cells']['sources']
    check('volumetric source enabled',src['enable'],True)
    check('cell source',src['terms']['energy'][0]['value'],cfg.get('q',24000.))
    for i,branch in enumerate('abc'):
        check('coolant '+branch,zone['fluid']['coolant-'+branch]['general']['material'],'eg50')
        reverse=branch in cfg.get('reverse','')
        inlet=bc['velocity_inlet'][('outlet-' if reverse else 'inlet-')+branch]
        outlet=bc['pressure_outlet'][('inlet-' if reverse else 'outlet-')+branch]
        check(branch+' speed',inlet['momentum']['velocity_magnitude']['value'],cfg.get('velocities',[.128]*3)[i])
        check(branch+' normal',inlet['momentum']['velocity_specification_method'],'Magnitude, Normal to Boundary')
        check(branch+' inlet temperature',inlet['thermal']['temperature']['value'],cfg.get('Tin',293.15))
        check(branch+' backflow temperature',outlet['thermal']['backflow_total_temperature']['value'],300.)
        check(branch+' pressure outlet',outlet['momentum']['gauge_pressure']['value'],0.)
        if sst:
            for port,pre in [(inlet,''),(outlet,'backflow_')]:
                tur=port['turbulence']
                check(branch+' '+pre+'method',tur['turbulence_specification'],'Intensity and Viscosity Ratio')
                check(branch+' '+pre+'intensity',tur[pre+'turbulent_intensity'],.05)
                check(branch+' '+pre+'ratio',tur[pre+'turbulent_viscosity_ratio'],cfg.get('ratio',10.))
        wall=bc['wall']['pipe-'+branch]
        check(branch+' slip condition',wall['momentum']['shear_condition'],'No Slip')
        check(branch+' wall motion',wall['momentum']['wall_motion'],'Stationary Wall')
        if sst:check(branch+' roughness',wall['turbulence']['roughness_height']['value'],0.)
    for name in exposed_zones(cfg):
        data=bc['wall'][name]['thermal']
        check(name+' boundary',data['thermal_condition'],'Convection')
        check(name+' ambient',data['free_stream_temp']['value'],cfg.get('ambient',300.))
        check(name+' h',data['heat_transfer_coeff']['value'],cfg.get('h_top' if name=='cell-top' else 'h_other',cfg.get('h',5.)))
    for name,wall in bc['wall'].items():
        if name not in exposed_zones(cfg) and 'thermal' in wall:
            data=wall['thermal']
            if name.endswith('-non-overlapping'):
                # Fluent keeps zero-flux placeholders even with a fully intersected join.
                from cff import Pair
                with Pair(wd/(cfg.get('name','Channel3')+'.cas.h5')) as pair:
                    count=pair.ft[name]['stop']-pair.ft[name]['start'] if name in pair.ft else 0
                check(name+' orphan faces',count,0)
                check(name+' inactive flux',data['heat_flux']['value'],0.)
                check(name+' matched area',read('area_checks')['Deck'],.366*.158)
                continue
            check(name+' heat exchange',data['thermal_condition'],'Coupled')
            if 'wall_thickness' in data:
                # The two wall zones expose the same thin-wall law in Fluent.
                # Verify properties on both sides. The physical jump is checked once per face.
                thickness=cfg.get('contact_thickness',{}).get(name.removesuffix('-shadow'),0.)
                check(name+' thickness',data['wall_thickness']['value'],thickness)
                if thickness:
                    check(name+' thermal material',data['material'],'interface-material')
                    check(name+' normal conduction only',data['enable_shell_conduction'],False)
                    check(name+' wall generation',data['heat_generation_rate']['value'],0.)
                    coating=read('materials')['solid']['interface-material']['thermal_conductivity']
                    check(name+' conductivity type',coating['option'],'value')
                    check(name+' conductivity',coating['value'],1.)
    check('gradient',sl['spatial_discretization']['gradient_scheme'],'least-square-cell-based')
    for k,y in sl['spatial_discretization']['discretization_scheme'].items():
        check('discretisation '+k,y,'second-order' if k=='pressure' else 'second-order-upwind')
    check('coupling',sl['p_v_coupling']['flow_scheme'],cfg.get('scheme','Coupled'))
    check('CFL',ctrl['p_v_controls']['flow_courant_number'],cfg.get('cfl',200.))
    for name,x in rst['equations'].items():
        check('convergence control '+name,x['check_convergence'],True)
        check('tolerance '+name,x['absolute_criteria'],cfg.get('etol',1e-8) if name=='energy' else cfg.get('tol',2e-7))
    table(res/'settings_checks.csv',rows)
    assert all(r['passed'] for r in rows)
    print(job,len(rows),'solver and physical inputs match')
if __name__=='__main__':
    constants()
    for job in sys.argv[1:]:parameters(job)

