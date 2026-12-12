"""Ansys Fluent 25.2 graphics helpers, executed by its embedded Python."""
import math, traceback, json, struct, hashlib
from pathlib import Path

def safe_state(x):
    try:return x.get_state()
    except Exception:return None

def available(x):
    try:return list(x.allowed_values())
    except Exception:return []

def try_set(x,value):
    try:
        if not x.is_active():return None
        x.set_state(value)
        return safe_state(x)
    except Exception:return None

def choice(x,options):
    vals=available(x)
    key=lambda v:''.join(t for t in str(v).lower() if t.isalnum())
    for name in options:
        for actual in vals:
            if key(name)==key(actual):
                if try_set(x,actual)==actual:return actual
    return safe_state(x)

class Views:
    def __init__(self,s,cfg,work,note,save):
        self.s,self.g=s,s.results.graphics
        self.sf=s.results.surfaces
        self.cfg=cfg
        self.work=work
        self.note,self.save=note,save
        self.plots=cfg['plots']
        self.active=cfg.get('names',[])
        self.frames={}
        self.failure={}
        self.info={}
        self.sources={}
        self.objects={}
        self.targets={}
        self.picture=self.g.picture
        self.picture.use_window_resolution=False
        self.g.colors.graphics_color_theme='white'
        try_set(self.g.colors.foreground,'black')
        states=self.g.views.display_states
        if 'paper' not in states.get_object_names():states['paper']={}
        for name in ('reflections','static_shadows','dynamic_shadows','grid_plane'):
            getattr(states['paper'],name).set_state('disable')
        states.apply(state_name='paper')
        for name in ('left_top','left_bottom','right_top','right_middle','right_bottom'):
            setattr(self.g.colors.titles,name,'')
        self.picture.invert_background=False
        self.info['picture']=safe_state(self.picture)
        self.info['colors']=safe_state(self.g.colors)
        self.info['views']=safe_state(states['paper'])
        self.save('native_settings',self.info)

    def include(self,name,sets):
        if self.active:return name in self.active
        return any(k in self.plots for k in sets.split()) or 'all' in self.plots

    def attempt(self,name,sets,func):
        if not self.include(name,sets):return
        try:
            self.note('Drawing '+name)
            func()
            self.note('Saved '+name)
        except Exception:
            self.failure[name]=traceback.format_exc()
            self.note('Failed '+name+' '+self.failure[name][-360:])
        self.save('native_failures',self.failure)
        self.save('native_settings',self.info)
        self.save('native_images',self.frames)

    def cut(self,axis,mm,which='all'):
        name='slice-'+which+'-'+axis+str(mm).replace('-','m').replace('.','p')
        if name in self.sources:return name
        if which=='all':
            sf=self.sf.plane_surface
            data={'method':{'x':'yz-plane','y':'zx-plane','z':'xy-plane'}[axis],axis:mm/1000.}
            if name not in sf.get_object_names():sf[name]={}
            item=sf[name]
            methods=available(item.method)
            self.info['plane_methods']=methods
            if axis=='y' and 'xz-plane' in methods:data['method']='xz-plane'
            item.method=data['method']
            getattr(item,axis).set_state(data[axis])
        else:
            sf=self.sf.iso_surface
            if name not in sf.get_object_names():sf[name]={}
            item=sf[name]
            self.info['default_iso']=safe_state(item)
            item.field=axis+'-coordinate'
            zs={'fluid':['coolant-'+i for i in 'abc'],'cell':['cells'],
                'platefluid':['aluminium','cap','coolant-a','coolant-b','coolant-c'],
                'plate':['aluminium','cap'],'al':['aluminium'],'mid':['coolant-b'],
                'stack':['cells']+(['spreaders'] if self.cfg.get('positions') else [])}[which]
            self.info['zone_choices']=available(item.zones)
            self.info['default_iso_coordinate']=safe_state(item)
            item.zones=zs
            item.iso_values=[mm*.001]
            state=item.get_state()
            if 'zones' in state and set(state['zones'])!=set(zs):
                raise RuntimeError('Unexpected iso-surface zone selection '+repr(state))
        self.sources[name]=safe_state(item)
        self.save('native_surfaces',self.sources)
        return name

    def rake(self,name,a,b,count=13):
        if name not in self.sources:
            sf=self.sf.rake_surface
            if name not in sf.get_object_names():sf[name]={'p0':[u*.001 for u in a],'p1':[u*.001 for u in b],'number_of_points':count}
            self.sources[name]=sf[name].get_state()
            self.save('native_surfaces',self.sources)
        return name

    def fixed(self,obj,limits):
        lo,hi=map(float,limits)
        applied=False
        try:
            ro=obj.range_option
            ro.option=next(t for t in ro.option.allowed_values() if 'off' in t.lower())
            ro.auto_range_off.minimum=lo
            ro.auto_range_off.maximum=hi
            try_set(ro.auto_range_off.clip_to_range,False)
            applied=True
        except Exception:pass
        try:
            rs=obj.range_options
            rs.auto_range=False
            rs.minimum=lo
            rs.maximum=hi
            if hasattr(rs,'clip_to_range'):try_set(rs.clip_to_range,False)
            applied=True
        except Exception:pass
        if not applied:raise ValueError('Cannot set contour limits '+str(limits))
        rs=safe_state(obj.range_options)
        if rs is not None and 'minimum' in rs:
            assert abs(rs['minimum']-lo)<1e-4 and abs(rs['maximum']-hi)<1e-4,rs
    def legend(self,obj,field,limits,palette=None):
        cm=obj.color_map
        if 'legend' not in self.info:
            self.info['legend']=safe_state(cm)
            for key in ('color','font_name','format','title_elements'):
                self.info[key+'_options']=available(getattr(cm,key))
        self.fixed(obj,limits)
        theme=palette or ('thermal' if 'temp' in field or 'heat' in field else 'flow')
        default={'thermal':['sequential-inferno','sequential-plasma','field-temperature'],
                 'flow':['sequential-viridis','sequential-cividis','field-velocity'],
                 'flow2':['aero','bgr-modern'],
                 'pressure':['diverging-cool-to-warm','field-pressure']}
        choice(cm.color,self.cfg.get('palettes',{}).get(theme,default[theme]))
        lo,hi=limits
        n=0 if hi-lo>=50 else 1 if hi-lo>=1.5 else 2 if hi-lo>.32 else 3
        cm.visible=True
        for fmt in ['%0.'+str(n)+'f','%.'+str(n)+'f']:
            if try_set(cm.format,fmt)==fmt:break
        vals=self.cfg.get('legend',{'size':40,'show_all':False,'user_skip':8,'font_automatic':False,'font_size':.037,'length':.55,'width':6.})
        for key,value in vals.items():
            try_set(getattr(cm,key),value)
        self.info['active_fonts']=available(cm.font_name)
        self.info['active_titles']=available(cm.title_elements)
        choice(cm.font_name,['Times New Roman','Times','Times-Roman','Arial','Helvetica'])
        choice(cm.title_elements,['Variable Name','Variable','Field Variable','None'])
        self.info['final_legend_example']=safe_state(cm)

    def contour(self,name,zones,field,limits,nodes=False,palette=None):
        if name in self.objects:return self.objects[name]
        ob=self.g.contour
        if name not in ob.get_object_names():ob[name]={}
        o=ob[name]
        if 'known_fields' not in self.info:
            self.info['known_fields']=available(o.field)
            self.info['zones']=available(o.surfaces_list)
            self.info['contour_defaults']=safe_state(o)
        o.field=field
        o.surfaces_list=zones
        o.filled=True
        o.node_values=nodes
        if nodes:try_set(o.boundary_values,True)
        if 'coloring' not in self.info:self.info['coloring']=available(o.coloring.option)
        if nodes:choice(o.coloring.option,['smooth'])
        self.legend(o,field,limits,palette)
        self.targets[name]=zones
        self.objects[name]=o
        return o

    def wire(self,name,zones):
        if name in self.objects:return self.objects[name]
        obj=self.g.mesh
        if name not in obj.get_object_names():obj[name]={'surfaces_list':zones,'options':{'faces':False,'edges':True}}
        o=obj[name]
        o.edge_type_options.edge_type='all'
        o.coloring.option='manual'
        o.coloring.manual.edges='black'
        self.targets[name]=zones
        self.objects[name]=o
        return o
    def streak(self,name,seeds,field,limits,skip=0):
        if name in self.objects:return self.objects[name]
        obj=self.g.pathline
        if name not in obj.get_object_names():obj[name]={'field':field,'release_from_surfaces':seeds}
        o=obj[name]
        self.info['pathline_defaults']=safe_state(o)
        self.info['pathline_styles']=available(o.style_attribute.style)
        o.step=int(self.cfg.get('steps',4800))
        if skip:try_set(o.skip,skip)
        for grp in ['style_attribute','style_attributes']:
            try:try_set(getattr(o,grp).line_width,self.cfg.get('line_width',2.0))
            except Exception:pass
        self.legend(o,field,limits)
        self.targets[name]=seeds
        self.objects[name]=o
        return o
    def scene(self,name,objects):
        if name in self.objects:return self.objects[name]
        scene=self.s.results.scene
        if name not in scene.get_object_names():
            scene[name]={}
            for i in objects:scene[name].graphics_objects.add(name=i)
        self.objects[name]=scene[name]
        return self.objects[name]

    def snap(self,name,o,camera,legend=True):
        # Positional quantities passed in mm, converted once to the solver's SI frame.
        target,vector,up,width,aspect=camera
        width=width*.001
        targ=[x*.001 for x in target]
        r=math.sqrt(sum(x*x for x in vector))
        pos=[x+v/r*.9 for x,v in zip(targ,vector)]
        px=int(self.cfg.get('pixel_width',2560))
        py=round(px/aspect)
        self.picture.x_resolution=px
        self.picture.y_resolution=py
        meta={'engine':'Ansys Fluent 2025 R2','source':self.cfg['source'],'object':safe_state(o),
              'camera':dict(position=pos,target=targ,width_m=width,height_m=width/aspect,up=up),
              'resolution':[px,py],'projection':'orthographic','legend':legend}
        def capture(path):
            o.display()
            cam=self.g.views.camera
            cam.projection(type='orthographic')
            # Orthogonal views can make the old up-vector parallel to the next optical axis.
            # Move off both axes before setting the final target and orientation.
            cam.position(xyz=[targ[0]+.512,targ[1]-.636,targ[2]+.627])
            cam.target(xyz=targ)
            cam.up_vector(xyz=up)
            cam.position(xyz=pos)
            cam.up_vector(xyz=up)
            cam.field(width=width,height=width/aspect)
            self.picture.save_picture(file_name=path.as_posix())
            data=path.read_bytes()
            assert data.startswith(b'\x89PNG') and len(data)>1500,'No usable PNG saved'
            return dict(bytes=len(data),sha256=hashlib.sha256(data).hexdigest(),
                        actual_pixels=struct.unpack('>II',data[16:24]))
        meta.update(capture(self.work/(name+'.png')))
        meta['object']=safe_state(o)
        meta['zones']=self.targets.get(meta['object']['name'],[])
        self.g.views.save_view(view_name='view-'+name)
        if self.cfg.get('with_clean',False) and legend and hasattr(o,'color_map'):
            # Keep the exact native model, branding and coordinates. Only switch the Fluent legend off.
            folder=self.work/'field'
            folder.mkdir(exist_ok=True)
            o.color_map.visible=False
            try:meta['field_only']=capture(folder/(name+'.png'))
            finally:o.color_map.visible=True
        self.frames[name]=meta

