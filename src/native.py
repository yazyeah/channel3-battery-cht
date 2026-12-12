"""Native, reproducible Fluent display objects from a converged case/data pair, no new iterations."""
from measure import metrics
from model import ports
import json,math
from pathlib import Path
from fluent_views import Views
src=base/'work'/cfg['source']
old=json.loads((src/'metrics.json').read_text())
ins,outs=old['inlets'],old['outlets']
post=metrics(s,cfg,ins,outs,True)
save('loaded_metrics',post)
save('loaded_conditions',s.setup.boundary_conditions.get_state())
save('loaded_materials',s.setup.materials.get_state())
save('loaded_zones',s.setup.cell_zone_conditions.get_state())
save('loaded_methods',s.solution.methods.get_state())
save('loaded_models',s.setup.models.get_state())
diff={}
for key,grp in old.items():
    if not isinstance(grp,dict):continue
    for k,v in grp.items():
        delta=abs(post[key][k]-v)
        diff[key+'/'+k]=delta
save('loaded_diff',diff)
note('Reload result max abs difference '+str(max(diff.values())))
assert max(diff.values())<5.e-5,'Check reload'
Z=[0,0,1]; Y=[0,1,0]
def view(x,y,z,vec,w,aspect=1.92,up=Z):
    return ([x,y,z],vec,up,w,aspect)
def top(x=163,y=2,w=461,aspect=1.945,z=-7.5):
    return view(x,y,z,Z,w,aspect,Y)
def front(x=162,y=0,z=50,w=474,aspect=2.29):
    return view(x,y,z,[0,-1,0],w,aspect,Z)
def right(x=183,y=-7,z=53,w=251,aspect=1.34):
    return view(x,y,z,[1,0,0],w,aspect,Z)
def tilt(x=162,y=4,z=0,w=465,aspect=1.94):
    return view(x,y,z,[-.34,-1.15,1.9],w,aspect,Z)
def oblique(x=164,y=0,z=51,w=488,aspect=1.605):
    return view(x,y,z,[-.58,-1.35,.65],w,aspect,Z)
def approach():
    return view(36,-74,-7.5,[-.2,-1.2,.24],85,1.96,Z)
def turn():
    return top(300,0,189,1.15)
def tip():
    return top(41,-40,116,1.22)
def render():
    V=Views(s,cfg,wd,note,save)
    note('White background and stationary lighting configured')
    pipe=['pipe-'+k for k in 'abc']
    faces=['cell-top','cell-end','cell-flank']
    plate=['plate-edge','cap-edge','lip','bottom']
    fins=bool(cfg.get('positions'))
    if fins:faces+=['fin-top','fin-flank']
    # Always use shared physical scales within each comparison.
    Tcell=cfg.get('Tcell',[290.,390.] if not fins else [290.,330.])
    Tplate=cfg.get('Tplate',[294.2,296.3] if not fins else [294.5,298.])
    Tfluid=cfg.get('Tfluid',[293.15,296.3] if not fins else [293.15,298.])
    vel=cfg.get('speed',[0.,.26])
    p=cfg.get('pressure',[-12.,116.])
    qa=cfg.get('heat_flux',[-500.,13000.])
    def zones(target):
        if isinstance(target,tuple):return [V.cut(*target)]
        if callable(target):return target()
        return target
    def field(name,sets,what,surfaces,limits,camera,nodes=False,palette=None):
        def f():
            o=V.contour('field-'+name,zones(surfaces),what,limits,nodes,palette)
            V.snap(name,o,camera)
        V.attempt(name,sets,f)
    def mesh(name,sets,surfaces,camera):
        def f():V.snap(name,V.wire('wire-'+name,zones(surfaces)),camera,False)
        V.attempt(name,sets,f)
    def stream(name,sets,what,method,limits,camera,skip=0):
        def f():
            if method=='full':seeds=ins
            else:
                seeds=[]
                for k,x in zip('abc',[20,40,60]):
                    if method=='branch' and k!='b':continue
                    side=1 if k not in cfg.get('reverse','') else -1
                    for j,dz in enumerate(cfg.get('rake_z',[-2.6,0.,2.6])):
                        rad=(cfg.get('rake_radius',3.85)**2-dz**2)**.5
                        seeds.append(V.rake('seed-'+k+str(j),[x-rad,side*78.8,-7.5+dz],[x+rad,side*78.8,-7.5+dz],cfg.get('seeds',19)))
            o=V.streak('trace-'+name,seeds,what,limits,skip)
            V.snap(name,o,camera)
        V.attempt(name,sets,f)
    field('assembly','probe overview cells repeat spreaders','temperature',faces+plate,Tcell,oblique(),True)
    field('body','cells','temperature',faces,Tcell,oblique(),True)
    field('coolant-speed','probe overview hydro repeat spreaders','velocity-magnitude',('z',-7.5,'fluid'),vel,top(),True)
    field('mid-speed','probe hydro','velocity-magnitude',('z',-7.5,'all'),vel,top(),True)
    field('wall-t','probe overview thermal repeat spreaders','wall-temperature',pipe,Tplate,tilt(),False)
    field('temperature-mid','probe overview thermal repeat spreaders','temperature',('z',-7.5,'fluid'),Tfluid,top(),True)
    field('cell-vertical','probe overview cells repeat spreaders','temperature',('y',0,'all'),Tcell,front(),True)
    field('plate-through','probe thermal repeat spreaders','temperature',('z',-7.5,'all'),Tfluid,top(),True)
    field('solid-gap','probe solids','temperature',('x',183,'all'),Tcell,right(),True)
    field('cell-hot','probe overview cells repeat spreaders','temperature',('z',92,'stack'),cfg.get('Tpeak',[376.,381.] if not fins else [317.,327.]),top(),True)
    field('detail-low','detail','temperature',('z',5,'stack'),cfg.get('Tlow',[304.,306.]),top(),True)
    field('detail-mid','detail','temperature',('z',57.5,'stack'),cfg.get('Tmid',[366.,370.]),top(),True)
    field('cell-broad','detail','temperature',('y',0,'all'),[290.,390.],front(),True)
    field('body-broad','detail','temperature',faces+plate,[290.,390.],oblique(),True)
    field('cell-peak','detail','temperature',('z',cfg.get('Zpk',107),'stack'),cfg.get('Tpkviz',[323.,325.]),top(),True)
    field('fin-track','detail','temperature',('y',-39,'all'),Tcell,oblique(),True)
    field('pressure','probe overview hydro repeat','pressure',('z',-7.5,'fluid'),p,tilt(),True,'pressure')
    field('wall-q','probe thermal repeat spreaders','heat-flux',pipe,qa,tilt())
    field('wall-shear','probe hydro repeat','wall-shear',pipe,[0.,2.1],tilt())
    if cfg.get('model','sst')=='sst':
        field('wall-y','probe mesh repeat','y-plus',pipe,[0.,.5] if cfg['mesh'].startswith('fine') else [0.,.75],tilt())
        field('turb-viscosity','hydro','viscosity-ratio',('z',-7.5,'fluid'),[0.,10.],top(),True)
    mesh('ports-mesh','probe mesh repeat',outs+['plate-edge','cap-edge','cell-flank'],approach())
    mesh('bend-mesh','mesh',('z',-7.5,'all'),top(319,38,70,1.54))
    mesh('pipe-mesh','mesh',pipe,tilt())
    mesh('pipe-close','mesh',pipe,view(319,25,-7.5,[-.48,-1.1,1.6],101,1.59,Z))
    mesh('coolant-mesh','mesh',('z',-7.5,'fluid'),top(318,35,89,1.25))
    mesh('stack-mesh','mesh',faces+plate+outs,oblique())
    mesh('combined-mesh','probe mesh',('x',181,'all'),right(z=2,w=206,aspect=2.6))
    mesh('throat-mesh','mesh',('y',-78.8,'all'),front(x=38,y=-78.8,z=-6.75,w=74,aspect=2.85))
    stream('speed-path','probe hydro overview repeat spreaders','velocity-magnitude','rake',vel,tilt())
    stream('speed-traces','hydro','velocity-magnitude','full',vel,tilt(),4)
    stream('heat-path','thermal','temperature','rake',Tfluid,tilt())
    stream('recovery','hydro','velocity-magnitude','branch',vel,view(299,-3,-7.5,[.7,-.83,1.64],182,1.18))
    field('speed-return','hydro repeat','velocity-magnitude',('z',-7.5,'fluid'),vel,turn(),True)
    field('speed-near','hydro','velocity-magnitude',('z',-7.5,'fluid'),vel,tip(),True)
    field('pressure-return','hydro','pressure',('z',-7.5,'fluid'),p,turn(),True,'pressure')
    field('pressure-surface','hydro','pressure',pipe,p,tilt(),False,'pressure')
    field('vorticity','hydro','vorticity-mag',('z',-7.5,'fluid'),[0.,190.],top(),True)
    for suffix,z in [('upper',-4.5),('lower',-10.5)]:
        field('speed-'+suffix,'hydro','velocity-magnitude',('z',z,'fluid'),vel,top(),True)
        field('temperature-'+suffix,'thermal repeat','temperature',('z',z,'fluid'),Tfluid,top(),True)
        field('all-'+suffix,'thermal','temperature',('z',z,'all'),Tfluid,top(),True)
    field('wall-t-plan','thermal','wall-temperature',pipe,Tplate,top())
    field('temperature-return','thermal','temperature',('z',-7.5,'fluid'),Tfluid,turn(),True)
    field('temperature-near','thermal','temperature',('z',-7.5,'fluid'),Tfluid,tip(),True)
    field('plate-cover','thermal spreaders','wall-temperature',['cell-base-shadow','lip']+(['fin-foot'] if fins else []),Tplate,tilt(),False)
    field('plate-lower','thermal repeat spreaders','wall-temperature',['bottom'],Tplate,top(),False)
    field('plate-t','thermal','temperature',('z',-1,'plate'),Tplate,top(),True)
    field('plate-top','thermal','temperature',('z',-0.35,'plate'),Tplate,top(),True)
    field('inside-plate','thermal','temperature',('z',-7.5,'al'),Tplate,top(),True)
    field('plate-inlet','thermal','temperature',('x',183,'platefluid'),Tfluid,right(z=-7.5,w=201,aspect=4.6),True)
    field('plate-return','thermal','temperature',('x',298,'platefluid'),Tfluid,right(z=-7.5,w=201,aspect=4.6),True)
    field('plate-y0','thermal','temperature',('y',.01,'platefluid'),Tfluid,front(z=-7.5,w=445,aspect=5.7),True)
    field('plate-bore','thermal','temperature',('x',183,'platefluid'),Tfluid,right(y=-39,z=-7.5,w=78,aspect=2.4),True)
    field('bottom-t','thermal repeat spreaders','wall-temperature',['cell-base'],Tplate,top(),False)
    field('bottom-q','thermal repeat','heat-flux',['cell-base'],[-1900.,-1650.],top(),False)
    field('exit-t','thermal','temperature',outs,Tfluid,front(x=36,y=-79,z=-7.5,w=74,aspect=2.9),True)
    field('exit-speed','hydro','velocity-magnitude',outs,vel,front(x=36,y=-79,z=-7.5,w=74,aspect=2.9),True)
    for x in [29,99,185,267,337]:
        field('cell-x'+str(x),'cells repeat spreaders','temperature',('x',x,'all'),Tcell,right(x=x),True)
    for y in [39,-39,68]:
        field('cell-y'+str(y).replace('-','m'),'cells repeat spreaders','temperature',('y',y,'all'),Tcell,front(),True)
    for h in [5,57.5,92,110]:
        field('layer-'+str(h).replace('.','p'),'cells repeat spreaders','temperature',('z',h,'stack'),Tcell,top(),True)
    field('cell-flank','cells spreaders','wall-temperature',['cell-flank'],Tcell,front(),True)
    field('cell-surface','cells spreaders','wall-temperature',['cell-top']+(['fin-top'] if fins else []),
          cfg.get('Tsurface',[372.,376.] if not fins else [318.,327.]),top(),True)
    def tilted_sections():
        return [V.cut('x',u,'all') for u in [29,99,185,267,337]]
    field('cuts-stack','solids repeat spreaders','temperature',tilted_sections,Tcell,
          view(176,0,47,[-1.2,-1.48,.73],459,1.66),True)
    field('cuts-plate','solids','temperature',lambda:[V.cut('x',u,'platefluid') for u in [40,110,180,250,320]],Tfluid,
          view(169,0,-6,[-.52,-1.01,.63],461,2.3),True)
    def cores():return [V.cut('x',x,'fluid') for x in [90,155,220,285]]
    field('cuts-fluid','solids','temperature',cores,Tfluid,tilt(),True)
    if fins:
        field('sheets','spreaders','wall-temperature',['cell-fin-shadow','fin-top','fin-flank'],Tcell,oblique(),True)
        field('cell-direct','spreaders','heat-flux',['cell-base'],cfg.get('direct_flux',[-1600.,0.]),top(),False)
        field('feet','spreaders','heat-flux',['fin-foot'],cfg.get('foot_flux',[0.,180000.]),tilt(),False)
    if V.frames:
        s.results.graphics.views.write_views(file_name=(wd/'section-views.vw').as_posix(),view_list=['view-'+k for k in V.frames])
    if cfg.get('save_views') and not V.failure:
        s.file.write_case_data(file_name=(wd/'Channel3.cas.h5').as_posix())
        note('Saved case/data including native display objects')
    if V.failure:raise RuntimeError('Display failures '+str(list(V.failure)))
    note('Native frames '+str(len(V.frames)))

if cfg['plots']!=['reload']:render()

