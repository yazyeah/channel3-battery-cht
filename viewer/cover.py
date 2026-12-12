"""Illustrative cutaway of the reference module. Render with Blender 4.5 in a separate environment."""
import os,sys,math,argparse
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import numpy as np
from geometry import BRANCHES,centreline
import bpy
from mathutils import Vector
import bmesh

def material(name,colour,metal,roughness,emit=None):
    mat=bpy.data.materials.new(name)
    mat.use_nodes=True
    p=mat.node_tree.nodes.get('Principled BSDF')
    p.inputs['Base Color'].default_value=(*colour,1)
    p.inputs['Metallic'].default_value=metal
    p.inputs['Roughness'].default_value=roughness
    p.inputs['Coat Weight'].default_value=.12
    p.inputs['Coat Roughness'].default_value=.19
    if emit:
        p.inputs['Emission Color'].default_value=(*emit[:3],1)
        p.inputs['Emission Strength'].default_value=emit[3]
    return mat

def assign(mesh,mat):
    mesh.data.materials.clear()
    mesh.data.materials.append(mat)
    return mesh

def soften(obj,r,segments):
    bevel=obj.modifiers.new('Edge highlight','BEVEL')
    bevel.angle_limit=math.radians(42.)
    bevel.segments=segments
    bevel.width=r/100.
    bevel.harden_normals=True
    weight=obj.modifiers.new('Defined planes','WEIGHTED_NORMAL')
    weight.keep_sharp=True

def plate(mat):
    path=ROOT/'work/cad/display/open_plate.stl'
    assert path.is_file(), 'Prepare the sectioned aluminium surface first'
    bpy.ops.wm.stl_import(filepath=str(path),use_facet_normal=False,forward_axis='Y',up_axis='Z')
    obj=bpy.context.object
    obj.name='Lower half of the plate'
    obj.rotation_euler=(0.,0.,math.pi)
    obj.scale=(.01,.01,.01)
    obj.location=((-183+29)*.01,0,0)
    bpy.context.view_layer.update()
    assert np.max(abs(np.array(obj.dimensions)-[3.66,1.58,.075]))<.00001, obj.dimensions
    bpy.ops.object.transform_apply(location=False,scale=True,rotation=True)
    b=bmesh.new();b.from_mesh(obj.data)
    for e in b.edges:e.smooth=e.is_manifold and e.calc_face_angle(0)<.63
    for f in b.faces:f.smooth=True
    b.to_mesh(obj.data);b.free()
    return assign(obj,mat)

def coolant(k,h,mat):
    # An analytic swept circular section, identical centreline and 10 mm diameter.
    p,v,s=centreline(k,25.,42,25.)
    t=np.c_[-v[:,1],v[:,0],np.zeros(len(v))]
    c=np.c_[p[:,0]-183.,p[:,1],np.full(len(p),h)]
    m=72
    a=2*np.pi*np.arange(m)/m
    q=c[:,None,:]+5.*(t[:,None,:]*np.cos(a)[None,:,None]+np.array([0.,0.,1.])*np.sin(a)[None,:,None])
    assert np.max(abs(np.linalg.norm(q-c[:,None,:],axis=2)-5.))<1.e-10
    assert abs(s[-1]-(700.8318530717959 if k=='a' else 706.8318530717959))<1.e-6
    v=np.arange(m*len(q)).reshape(-1,m)
    faces=np.stack([v[:-1],np.roll(v[:-1],-1,axis=1),np.roll(v[1:],-1,axis=1),v[1:]],-1).reshape(-1,4)
    mesh=bpy.data.meshes.new(k+' liquid envelope')
    mesh.from_pydata((q.reshape(-1,3)/100.).tolist(),[],faces.tolist()+[v[0,::-1].tolist(),v[-1].tolist()])
    mesh.update()
    for f in mesh.polygons:f.use_smooth=f.index<len(faces)
    obj=bpy.data.objects.new('Passage '+k.upper(),mesh)
    bpy.context.collection.objects.link(obj)
    return assign(obj,mat)

def batteries(mat,base):
    items=[]
    for i in range(12):
        bpy.ops.mesh.primitive_cube_add(size=1.,location=((-154+28*i)/100.,0,(base+57.5)/100.))
        b=bpy.context.object
        b.name='Cell %02d'%(i+1)
        b.dimensions=(.28,1.48,1.15)
        bpy.ops.object.transform_apply(location=False,rotation=False,scale=True)
        soften(b,.88,6)
        items.append(assign(b,mat))
    return items

def area_light(name,xyz,target,col,power,size):
    data=bpy.data.lights.new(name,'AREA')
    data.energy=power
    data.color=col
    data.shape='RECTANGLE'
    data.size=size[0];data.size_y=size[1]
    obj=bpy.data.objects.new(name,data)
    obj.location=xyz;obj.rotation_euler=(Vector(target)-Vector(xyz)).to_track_quat('-Z','Y').to_euler()
    bpy.context.collection.objects.link(obj)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--width',default=1920,type=int)
    p.add_argument('--samples',default=288,type=int)
    p.add_argument('--camera',type=float,nargs=3,default=(-.57,-1.55,1.19))
    p.add_argument('--angle',default=0.,type=float)
    p.add_argument('--cpu',action='store_true')
    p.add_argument('--base',default=164.,type=float)
    p.add_argument('--rise',default=38.,type=float)
    p.add_argument('--palette',choices=['amber','teal','ice','steel'],default='amber')
    p.add_argument('--name',default='cover')
    args=p.parse_args()
    bpy.ops.wm.read_factory_settings(use_empty=True)
    sc=bpy.context.scene
    sc.render.engine='CYCLES'
    sc.render.threads_mode='FIXED'
    sc.render.threads=2
    sc.cycles.samples=args.samples
    sc.cycles.use_denoising=False
    sc.cycles.max_bounces=4
    sc.cycles.seed=18
    sc.cycles.use_adaptive_sampling=True
    sc.cycles.adaptive_threshold=.012
    sc.render.dither_intensity=0.
    if not args.cpu:
        try:
            prefs=bpy.context.preferences.addons['cycles'].preferences
            prefs.compute_device_type='OPTIX'
            prefs.refresh_devices()
            print([(d.name,d.type) for d in prefs.devices],flush=True)
            if any(d.type=='OPTIX' for d in prefs.devices):
                sc.cycles.device='GPU'
                for d in prefs.devices:d.use=d.type=='OPTIX'
        except Exception as e: print('CPU render',str(e),flush=True)
    sc.render.film_transparent=False
    sc.world=bpy.data.worlds.new('Black studio')
    sc.world.use_nodes=True
    sc.world.node_tree.nodes['Background'].inputs['Strength'].default_value=0.
    sc.render.resolution_x=args.width
    sc.render.resolution_percentage=100
    sc.render.image_settings.file_format='PNG'
    sc.render.image_settings.color_mode='RGB'
    sc.view_settings.view_transform='AgX'
    sc.view_settings.look='AgX - Medium High Contrast'
    sc.view_settings.exposure=-1.14
    metal=material('Satin aluminium',(.48,.53,.61),.84,.30)
    cell=material('Graphite',(.087,.103,.128),.82,.28)
    props={'amber':((.9,.18,.016),(1.,.12,.006,1.18)),
           'ice':((.36,.68,.91),(.32,.73,1.,1.36)),
           'steel':((.52,.6,.68),(.13,.17,.21,.5)),
           'teal':((.035,.42,.60),(.025,.50,.86,1.25))}
    col,glow=props[args.palette]
    liquid=material('Liquid colour key',col,.52,.19,glow)
    objects=[plate(metal)]+[coolant(k,args.rise,liquid) for k in BRANCHES]+batteries(cell,args.base)
    area_light('Upper left key',(-2.4,-2.4,4.8),(0,0,1),(.94,.96,1.),205,(3.4,.84))
    area_light('Top grazing reflection',(2.6,4.2,5.64),(.1,0,2.4),(.78,.9,1.),310,(3.94,1.0))
    area_light('Front reflection',(4.0,-3.9,-.1),(.1,-.7,2.14),(.89,.95,1.),76,(3.6,.57))
    area_light('Edge',(.6,2.35,3.15),(0,0,1.55),(.74,.86,1.),125,(4.0,.48))
    area_light('Right reflection',(3.7,-2.7,1.5),(.3,0,1.2),(.86,.93,1.),88,(.64,4.26))
    area_light('Plate side',(-3.5,1.8,.84),(-.3,0,.34),(.71,.81,1.),125,(1.36,2.32))
    area_light('Key onto base',(.58,-1.8,.8),(0,-.27,.02),(.93,.94,1.),24,(3.0,.24))
    area_light('Narrow rim',(-3.6,-.44,2.5),(-1.3,-.42,1.75),(.81,.90,1.),42,(.38,2.8))
    bpy.context.view_layer.update()
    data=bpy.data.cameras.new('Axonometric')
    data.type='ORTHO'
    eye=Vector(args.camera).normalized()
    q=(-eye).to_track_quat('-Z','Y')
    if args.angle:
        from mathutils import Quaternion
        q=q @ Quaternion((0,0,1),math.radians(args.angle))
    matrix=q.inverted().to_matrix()
    corners=[matrix @ (obj.matrix_world @ Vector(x)) for obj in objects for x in obj.bound_box]
    coords=np.array(corners)
    mins=coords.min(0);maxs=coords.max(0)
    centre=q @ Vector(.5*(mins+maxs))
    width=maxs[0]-mins[0];height=maxs[1]-mins[1]
    sc.render.resolution_y=round(args.width*height/width)
    data.ortho_scale=max(width,height)*1.037
    camera=bpy.data.objects.new('Camera',data)
    camera.location=centre+eye*12.
    camera.rotation_euler=q.to_euler()
    bpy.context.collection.objects.link(camera)
    sc.camera=camera
    sc.render.filepath=str(ROOT/'viewer'/(args.name+'.png'))
    print('Frame',sc.render.resolution_x,sc.render.resolution_y,sc.cycles.device,flush=True)
    bpy.ops.render.render(write_still=True)
if __name__=='__main__':main()
