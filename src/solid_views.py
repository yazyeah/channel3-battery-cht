"""Three-dimensional CAD views. Use the STEP faces and separately colour its swept passages."""
from pathlib import Path
import numpy as np
import pyvista as pv
from geometry import ROOT,BRANCHES,centreline,audit_step
import gmsh

OUT=ROOT/'report'/'figures'
WORK=ROOT/'work'/'cad'
for d in (OUT,WORK):d.mkdir(exist_ok=True,parents=True)
PALETTE=['#215777','#148678','#CA682D']
EDGE='#293E50'
AL='#ABB9C1'

def cad_surface(section=False):
    if not (ROOT/'inputs/3.STEP').is_file():
        name=WORK/('open_plate.stl' if section else 'plate.stl')
        if not name.is_file():
            raise FileNotFoundError('Create both display surfaces with parametric.py --stl first')
        return display_surface(name,section)
    gmsh.initialize()
    gmsh.option.setNumber('General.Terminal',0)
    occ=gmsh.model.occ
    occ.importShapes(str(ROOT/'inputs/3.STEP'))
    occ.synchronize()
    bodies=gmsh.model.getEntities(3)
    plate=min(bodies,key=lambda tag:occ.getBoundingBox(*tag)[2])
    assert len(bodies)==13
    occ.remove([b for b in bodies if b!=plate],recursive=True)
    if section:
        tool=occ.addBox(-400,-100,-7.5,500,200,60)
        occ.cut([plate],[(3,tool)])
    occ.synchronize()
    gmsh.option.setNumber("Mesh.MeshSizeMax",4.)
    gmsh.option.setNumber("Mesh.MeshSizeMin",.4)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature",48)
    gmsh.model.mesh.generate(2)
    name=WORK/('open_plate.stl' if section else 'plate.stl')
    gmsh.option.setNumber("Mesh.Binary",1)
    gmsh.write(str(name))
    gmsh.finalize()
    return display_surface(name,section)

def display_surface(name,section):
    surf=pv.read(name)
    surf.points[:,:2]*=-1
    surf.points[:,0]+=29.
    assert np.allclose(surf.bounds,[0,366,-79,79,-15,-7.5 if section else 0.],rtol=0,atol=.001)
    surf=surf.clean(tolerance=.00005,absolute=True)
    return surf.compute_normals(split_vertices=True,feature_angle=28.,auto_orient_normals=True)

def passage(k):
    p,t,ss=centreline(k,1.2,24,1.1)
    t=np.c_[-t[:,1],t[:,0],np.zeros(len(t))]
    phi=2*np.pi*np.arange(64)/64.
    c=np.c_[p,np.full(len(p),-7.5)]
    ring=c[:,None,:]+5*(t[:,None,:]*np.cos(phi)[None,:,None]+np.array([0,0,1.])*np.sin(phi)[None,:,None])
    v=np.arange(len(ring)*64).reshape(len(ring),64)
    idx=np.stack([v[:-1],np.roll(v[:-1],-1,axis=1),np.roll(v[1:],-1,axis=1),v[1:]],axis=-1).reshape(-1,4)
    f=np.r_[np.column_stack([np.full(len(idx),4),idx]).ravel(),64,v[0,::-1],64,v[-1]]
    mesh=pv.PolyData(ring.reshape(-1,3),f)
    return mesh.compute_normals(split_vertices=True,feature_angle=40.,auto_orient_normals=True)

def plotter(size=(2500,1500)):
    p=pv.Plotter(off_screen=True,window_size=list(size),lighting='three lights')
    p.set_background('white')
    p.enable_anti_aliasing('ssaa')
    return p

def finish(p,name,focus,vector,height,up=(0,0,1)):
    v=np.array(vector,dtype=float)
    focus=np.array(focus,dtype=float)
    p.camera_position=[focus+1200*v/np.linalg.norm(v),focus,np.array(up,float)]
    p.enable_parallel_projection()
    p.camera.parallel_scale=height*.5
    p.reset_camera_clipping_range()
    p.show(screenshot=OUT/(name+'.png'),auto_close=True)

def block(p,b,col,edges=True,opacity=1.):
    p.add_mesh(b,color=col,ambient=.32,diffuse=.64,specular=.13,specular_power=30,opacity=opacity)
    if edges:
        e=b.extract_feature_edges(feature_angle=36.,boundary_edges=True,feature_edges=True,non_manifold_edges=False,manifold_edges=False)
        p.add_mesh(e,color=EDGE,line_width=1.7,opacity=opacity,lighting=False)

def cells(p,dz=0.,fins=(),spread=False):
    x=15.-len(fins)*.5
    for i in range(1,13):
        col=['#C7D8DF','#DCE6EA'][i%2]
        b=pv.Box(bounds=(x,x+28.,-74,74,dz,dz+115.))
        block(p,b,col)
        x+=28
        if i in fins:
            block(p,pv.Box(bounds=(x,x+1.,-74.,74.,0.,115.)), '#C87530',edges=False)
            x+=1
def main():
    if (ROOT/'inputs/3.STEP').is_file():audit_step()
    whole=cad_surface()
    openplate=cad_surface(True)
    ducts={k:passage(k) for k in BRANCHES}
    p=plotter((2600,1650))
    block(p,whole,AL)
    cells(p)
    for i,k in enumerate(BRANCHES):
        p.add_mesh(ducts[k],color=PALETTE[i],smooth_shading=True,ambient=.42)
    finish(p,'assembled',[183,0,50],[-.57,-1.22,.65],281)
    p=plotter((2600,1650))
    block(p,openplate,AL,False)
    for i,k in enumerate(BRANCHES):
        p.add_mesh(ducts[k],color=PALETTE[i],smooth_shading=True,ambient=.35,specular=.18)
    finish(p,'exposed',[183,0,-8],[-.44,-1.2,1.9],272)
    p=plotter((2600,1480))
    block(p,openplate,AL,False)
    for i,k in enumerate(BRANCHES):
        p.add_mesh(ducts[k].translate([0,0,40.],inplace=False),color=PALETTE[i],smooth_shading=True,
                   ambient=.33,diffuse=.65,specular=.25,specular_power=35)
    finish(p,'ducts',[183,0,11.],[-.36,-1.5,1.34],234)
    p=plotter((2600,1780))
    block(p,whole,AL)
    for i,k in enumerate(BRANCHES):
        p.add_mesh(ducts[k],color=PALETTE[i],smooth_shading=True,ambient=.35)
    cells(p,dz=38.,fins=(1,3,5,7,9,11))
    finish(p,'fins',[183,0,69],[-.53,-1.5,.74],295)
    print('CAD and coolant solid views written')

if __name__=='__main__':main()
