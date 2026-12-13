"""Faithful spatial renderings of Fluent cell and surface data.

Data colours are unlit and piecewise constant. Only context geometry is shaded.
The plotting frame and scalar bar are supplied as vector graphics.
"""
import sys, json, time, gc
from pathlib import Path
import numpy as np
import pyvista as pv
from PIL import Image
from scipy.spatial import cKDTree
import matplotlib as mpl
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
from plates import Data,FIG,COL,INK,BRANCHES,plt,new,save,cm,panel
from audit import readj,write
from cff import Pair
from solid_views import EDGE,AL,block

def plotter(width,height):
    p=pv.Plotter(off_screen=True,window_size=(width,height),lighting='three lights')
    p.set_background('white')
    p.enable_anti_aliasing('ssaa')
    return p

def render(p,output,focus,vector,height,up=(0.,0.,1.)):
    focus=np.array(focus,dtype=float)
    v=np.array(vector,dtype=float)
    p.camera_position=[focus+900*v/np.linalg.norm(v),focus,np.asarray(up,dtype=float)]
    p.enable_parallel_projection()
    p.camera.parallel_scale=height*.5
    p.reset_camera_clipping_range()
    p.show(screenshot=output,auto_close=True)

def poly(vertices,conn,as_grid=False):
    conn=np.asarray(conn)
    ids,indices=np.unique(conn,return_inverse=True)
    c=indices.reshape(conn.shape)
    f=np.column_stack([np.full(len(c),c.shape[1]),c]).ravel()
    if as_grid:
        return pv.UnstructuredGrid(f,np.full(len(c),pv.CellType.HEXAHEDRON,dtype=np.uint8),vertices[ids])
    return pv.PolyData(vertices[ids],f)

def coloured(plot,g,data,cmap,lim):
    assert g.n_cells==len(data) and np.isfinite(data).all()
    col=np.asarray(cmap(Normalize(*lim,clip=True)(data),bytes=True),np.uint8)[:,:3]
    g.cell_data['measured']=np.array(data)
    g.cell_data['rgb']=col
    plot.add_mesh(g,scalars='rgb',rgb=True,show_scalar_bar=False,lighting=False,show_edges=False,
                  preference='cell',interpolate_before_map=False)
    return dict(n_cells=g.n_cells,minimum=float(np.min(data)),maximum=float(np.max(data)),
                span=list(lim),below=int(np.sum(data<lim[0])),above=int(np.sum(data>lim[1])))
def wire(p,g,color,width):
    edges=g.extract_all_edges()
    p.add_mesh(edges,color=color,line_width=width,lighting=False)

def face(d,c,name):
    points=c.nodes*1000.
    ctr,A,conn=c.surface(name)
    n,ix=conn
    assert np.all(np.isin(n,[3,4])),name
    xyz=d.wall[name+'__x']
    outputs={k.split('__')[1]:d.wall[k] for k in d.wall if k.startswith(name+'__')}
    if not np.allclose(ctr,xyz,atol=1e-11,rtol=0):
        err,idx=cKDTree(xyz).query(ctr)
        assert np.max(err)<1e-10 and len(np.unique(idx))==len(xyz)
        outputs={k:v[idx] for k,v in outputs.items()}
    assert np.allclose(outputs['A'],A,atol=1e-12)
    ids,remap=np.unique(ix,return_inverse=True)
    entries=np.empty(len(ix)+len(n),np.int64)
    offset=np.cumsum(np.r_[0,n[:-1]+1])
    keep=np.ones(len(entries),dtype=bool)
    keep[offset]=False
    entries[keep]=remap
    entries[offset]=n
    return pv.PolyData(points[ids],entries),outputs

def grid_focus(d,out,scale=1.):
    xyz=d.mesh['nodes']
    section=d.info['profiles']['b']
    pos=np.asarray(section['centre_mm'])
    j=d.info['settings'][0]
    uv=d.centre
    n=d.nf
    sel=(pos[:-1,0]>289)&(pos[:-1,1]>6)&(pos[:-1,1]<45)
    conn=d.mesh['conn1'].reshape(-1,n,8)[sel]
    nwall=j*4*d.info['settings'][2]
    off=d.info['profiles']['a']['steps']*nwall
    cc=d.mesh['conn3'][off:off+section['steps']*nwall].reshape(-1,nwall,8)[sel]
    p=plotter(round(1900*scale),round(1230*scale))
    f=poly(xyz,conn.reshape(-1,8),True).extract_surface(algorithm='dataset_surface')
    p.add_mesh(f,color='#C5E2EC',smooth_shading=False,ambient=.63,diffuse=.38,
               show_edges=True,edge_color='#123D57',line_width=1.28*scale)
    c2=cc.reshape(-1,8)
    c2=c2[xyz[c2,2].mean(axis=1)<-7.5]
    a=poly(xyz,c2,True).extract_surface(algorithm='dataset_surface')
    p.add_mesh(a,color='#F3DDC3',ambient=.55,diffuse=.46,
               show_edges=True,edge_color='#75401F',line_width=1.28*scale)
    render(p,out/'grid_corner.png',[310,23,-7.5],[-1.1,-1.44,1.04],46.)
    # A channel entrance with the surrounding metal and all radial layers.
    p=plotter(round(1900*scale),round(1230*scale))
    cc=cc[:6].reshape(-1,8)
    fc=conn[:6].reshape(-1,8)
    for bb,fc0,ec0 in [(cc,'#F2D4AF','#74421F'),(fc,'#C3DFEB','#1A4963')]:
        body=poly(xyz,bb,True).extract_surface(algorithm='dataset_surface')
        p.add_mesh(body,color=fc0,ambient=.61,diffuse=.4,
                   show_edges=True,edge_color=ec0,line_width=1.43*scale)
    middle=xyz[fc].reshape(-1,3).mean(axis=0)
    render(p,out/'grid_zoom.png',middle,[-1.6,-.89,.48],21.)
    print('Rendered mesh detail',flush=True)

def plates(d,c,out,scale=1.):
    lo,hi=(294.2,296.3) if not d.cfg.get('positions') else (294.,298.)
    data={}
    # The upper contact, wall skins and underside are separated by display translations.
    p=plotter(round(2350*scale),round(1570*scale))
    for name,dz in [('bottom',-61.),('pipe-a',0.),('pipe-b',0.),('pipe-c',0.),('cell-base',59.)]:
        g,f=face(d,c,name)
        g.translate((0.,0.,dz),inplace=True)
        data[name]=coloured(p,g,f['T'],cm.lajolla_r,(lo,hi))
        if name in ['bottom','cell-base']:
            line=g.extract_feature_edges(feature_angle=60.,boundary_edges=True,non_manifold_edges=False,
                                    feature_edges=False,manifold_edges=False)
            p.add_mesh(line,color=INK,line_width=1.4,lighting=False)
    render(p,out/'separated.png',[183,0,-7.5],[-.18,-1.75,.69],277.)
    return data

def spreader_style(cfg):
    if not cfg.get('positions'):
        return 'baseline_3d','stack3d',(295.,385.),[295,310,325,340,355,370,385]
    thick=cfg.get('insert_width_mm',1.)
    if isinstance(thick,list):
        name=cfg['mesh'].split('_',1)[1]
        assert name in {'tailored1','tailored4','balanced1','balanced4'}
        assert len(thick)==6 and abs(sum(thick)-6.*int(name[-1]))<1e-9
        if name.endswith('1'):
            bounds,ticks=(295.,330.),[295,300,305,310,315,320,325,330]
        else:
            bounds,ticks=(294.,310.),[294,296,298,300,302,304,306,308,310]
        return name+'_3d',name+'-3d',bounds,ticks
    if thick==3. and len(cfg['positions'])==8:
        return 'eight_3d','eight3d',(294.,310.),[294,296,298,300,302,304,306,308,310]
    if thick==4.:
        return 'thick_3d','thick3d',(294.,310.),[294,296,298,300,302,304,306,308,310]
    if thick==1. and list(cfg['positions'])==[1,3,5,7,9,11]:
        return 'fins_3d','spreader3d',(295.,330.),[295,300,305,310,315,320,325,330]
    raise ValueError('No dedicated plate for this design')
def volume(d,out,scale=1.,mode='slice'):
    data={}
    lim=spreader_style(d.cfg)[2]
    xyz=d.mesh['nodes']
    ax=d.data['xyz']
    P=d.data['zone']
    p=plotter(round(2100*scale),round(1400*scale))
    for block_no,zone in [(5,5),(7,7)]:
        if not np.any(P==zone):continue
        conn=d.mesh['conn'+str(block_no)]
        xx,yy,zz=ax[P==zone].T
        vals=d.T[P==zone]
        assert vals.min()>=lim[0] and vals.max()<=lim[1],(zone,vals.min(),vals.max(),lim)
        assert np.max(abs(xyz[conn].mean(axis=1)-ax[P==zone]))<2e-6
        if mode=='slice':
            mask=(xx<99.)|(yy>0.)|(xx>268.)|(zz<28.)
        elif mode=='levels':
            mask=(xx<99.)&(zz<40.) | ((xx>=99.)&(xx<189.)&(zz<70.)) | ((xx>=189.)&(xx<269.)&(zz<92.)) | (xx>=269.)
        elif mode=='fins':
            mask=(xx<=85.)|(xx>286.)|(zone==7)
        elif mode=='sections':
            ux=np.unique(np.round(xx,5))
            targets=np.array([29,99,185,267,337])
            col=ux[np.argmin(abs(ux[:,None]-targets[None,:]),axis=0)]
            mask=np.isin(np.round(xx,5),col)&(zone==5)
        else:raise ValueError(mode)
        if not np.any(mask):continue
        solid=poly(xyz,conn[mask],True)
        solid.cell_data['T']=vals[mask]
        skin=solid.extract_surface(algorithm='dataset_surface')
        data['zone'+str(zone)]=coloured(p,skin,skin.cell_data['T'],cm.batlow,lim)
        line=skin.extract_feature_edges(feature_angle=60.,boundary_edges=True,non_manifold_edges=False,
                             feature_edges=True,manifold_edges=False)
        p.add_mesh(line,color='#18273C',line_width=1.6*scale,lighting=False)
    floor=pv.read(str(d.work.parents[0]/'cad'/'display'/'plate.stl'))
    floor.points[:,:2]*=-1
    floor.points[:,0]+=29.
    floor=floor.clean(tolerance=.00005,absolute=True).compute_normals(split_vertices=True,feature_angle=30.,auto_orient_normals=True)
    block(p,floor,AL,False)
    if mode=='sections':v=[-1.7,-1.35,.97]
    else:v=[-.74,-1.31,.86]
    render(p,out/('stack_'+mode+'.png'),[183,-1,51.],v,297.5)
    return data

def packets(d,c,out,scale=1.,field='flux',view='all'):
    out=Path(out)
    p=plotter(round(scale*2300),round(scale*1370))
    data={}
    for k in BRANCHES:
        g,f=face(d,c,'pipe-'+k)
        if field=='flux':vals,cmap,limits=f['Q']/f['A']*.001,cm.batlow,(0.,5.)
        elif field=='shear':vals,cmap,limits=np.linalg.norm(f['shear'],axis=1)/f['A'],cm.oslo_r,(0.,1.)
        elif field=='yp':vals,cmap,limits=f['yp'],cm.lapaz,(0.,.50)
        elif field=='T':vals,cmap,limits=f['T'],cm.lajolla_r,(294.2,296.3)
        else:raise ValueError(field)
        data[k]=coloured(p,g,vals,cmap,limits)
    if view=='return':
        target,v,height=[320,1,-7.5],[1.15,-.49,1.22],116.
    elif view=='ports':
        target,v,height=[45,-46,-7.5],[-.60,-.87,1.15],105.
    else:
        target,v,height=[179,0,-7.5],[-.35,-1.36,2.2],243.
    render(p,out/(field+'_'+view+'.png'),target,v,height)
    return data

def paper_pair(folder,out,stem,items,cmap,clim,label,ext='neither',height=62,ticks=None):
    fig=new(160,height+15)
    hn=height/(height+15.)
    for j,(key,title) in enumerate(items):
        ax=fig.add_axes([.008+.5*j,.21,.485,hn*.87])
        im=Image.open(folder/(key+'.png')).convert('RGB')
        ax.imshow(im,interpolation='none')
        ax.axis('off')
        panel(ax,'ab'[j],title,y=1.021)
    bar=fig.add_axes([.222,.129,.548,.041])
    cb=fig.colorbar(ScalarMappable(cmap=cmap,norm=Normalize(*clim)),cax=bar,orientation='horizontal',extend=ext)
    cb.set_label(label,labelpad=1.0)
    if ticks is not None:cb.set_ticks(ticks)
    save(fig,stem,out)

def pairs(folder,out,fin=False,cfg=None):
    if not fin:
        paper_pair(folder,out,'stack3d',[('stack_slice','Cutaway through the stack'),('stack_levels','Stepped horizontal cuts')],cm.batlow,(295.,385.),'Cell temperature (K)',ticks=[295,310,325,340,355,370,385])
        paper_pair(folder,out,'flux3d',[('flux_ports','Final turns and outlet legs'),('flux_return','Return bends')],cm.batlow,(0.,5.),'Heat flux into the coolant (kW m$^{-2}$)',ext='both',height=54)
        paper_pair(folder,out,'surfaces3d',[('separated','Contact, tube walls and underside'),('T_return','Tube walls at the return bends')],cm.lajolla_r,(294.2,296.3),'Wall temperature (K)',ticks=[294.2,294.5,294.8,295.1,295.4,295.7,296.,296.3])
    else:
        _,figure,limits,ticks=spreader_style(cfg)
        paper_pair(folder,out,figure,[('stack_slice','Cutaway of the modified stack'),('stack_fins','Exposed spreaders and end cells')],cm.batlow,limits,'Solid temperature (K)',ticks=ticks)

def main(job,output=FIG,scale=1.,plots='grid,stack,plates,tubes'):
    d=Data(job)
    out=Path(output)
    out.mkdir(exist_ok=True,parents=True)
    views=out/spreader_style(d.cfg)[0]
    views.mkdir(exist_ok=True,parents=True)
    scale=float(scale)
    plots=plots.split(',')
    stats={}
    fin=bool(d.cfg.get('positions'))
    if 'grid' in plots:grid_focus(d,out,scale)
    if 'stack' in plots:
        for mode in (['slice','fins'] if fin else ['slice','levels','sections']):
            stats['stack_'+mode]=volume(d,views,scale,mode)
            gc.collect()
    case=d.work/(d.cfg.get('name','Channel3')+'.cas.h5')
    with Pair(case) as c:
        if 'plates' in plots and not fin:stats['plates']=plates(d,c,views,scale)
        if 'tubes' in plots and not fin:
            for field,view in [('flux','return'),('flux','ports'),('T','return'),('flux','all'),('shear','return')]:
                stats[field+'_'+view]=packets(d,c,views,scale,field,view)
                gc.collect()
    if set(['stack','plates','tubes']).issubset(plots) or 'pairs' in plots:pairs(views,out,fin,d.cfg)
    write(views/'data_ranges.json',stats)
    d.close()

if __name__=='__main__':main(*sys.argv[1:])

