"""Signed passage-normal velocity on the real CFF face mesh."""
import gc
import numpy as np
from PIL import Image
import pyvista as pv
from matplotlib.collections import PolyCollection
from matplotlib.colors import TwoSlopeNorm
from matplotlib.cm import ScalarMappable
from matplotlib.ticker import FormatStrFormatter
from audit import ROOT,write,sha,readj
from internal_flow import OUT
from plates import FIG, new, save, panel, INK, cm
from volumes import plotter, render, poly

NORM = TwoSlopeNorm(0., -.06, .26)
CMAP = cm.vik


def rgb(v):
    assert v.min()>=NORM.vmin and v.max()<=NORM.vmax
    return CMAP(NORM(v),bytes=True)[:,:3]


def branch(f,key):
    q = f["section"]
    s = f[key+"_s"]
    xy = f[key+"_centre"]
    axis = f[key+"_tangent"]
    speed = f[key+"_speed"]
    area = f[key+"_area"]
    fraction = f[key+"_reverse"]/f[key+"_net"]
    target = int(np.argmax(fraction))
    assert abs((np.minimum(speed[target],0.) @ area)/(speed[target] @ area)+fraction[target])<1e-11
    return q, s, xy, axis, speed, target


def assemble(q, centre, direction):
    # The transverse coordinate is positive on the left looking downstream.
    out=np.zeros(q.shape[:-1]+(3,))
    out[...,:2]=centre+q[...,0,None]*np.array([-direction[1],direction[0]])
    out[...,2]=q[...,1]-7.5
    return out


def line(points, p, width, color):
    g = pv.lines_from_points(points)
    p.add_mesh(g, color=color, lighting=False, line_width=width)


def elbow(f,key,path):
    q,s,xy,t,u,j = branch(f,key)
    g = plotter(1780,1285)
    # Use the actual transverse polygons at four full sections on the sweep.
    delta = [-29., -18., -8., 0., 10.]
    which = [np.argmin(abs(s-s[j]-v)) for v in delta]
    ia,ib = [np.argmin(abs(s-s[j]-v)) for v in [-34.,12.]]
    assert len(set(which))==5 and which[3]==j
    wire=q[-36:,1,:]
    B=np.stack([assemble(wire,xy[k],t[k]) for k in range(ia,ib+1)])
    for m in range(0,36,3):
        line(B[:,m],g,1.46,"#A3B4BE")
    for k in list(range(0,len(B)-1,5))+[len(B)-1]:
        ring=np.concatenate([B[k],B[k,:1]])
        line(ring,g,2.18 if k in [0,len(B)-1] else 1.17,
             "#465D6D" if k in [0,len(B)-1] else "#C0CED6")
    for k in which:
        xyz=assemble(q,xy[k],t[k])
        normal=np.array([*t[k],0.])
        assert np.max(abs(xyz.reshape(-1,3)@normal-xy[k]@t[k]))<1e-8
        surface=poly(xyz.reshape(-1,3),np.arange(q.size//2).reshape(-1,4))
        assert abs(surface.area-np.pi*25)<1.e-8
        surface.cell_data["un"]=u[k]
        surface.cell_data["rgb"]=rgb(u[k])
        g.add_mesh(surface,scalars="rgb",rgb=True,lighting=False,show_edges=False,preference="cell",show_scalar_bar=False)
        ring=np.concatenate([B[k-ia],B[k-ia,:1]])
        line(ring,g,3.0 if k==j else 1.9, "#0B1828" if k==j else "#668393")
    # Tangential arrows at the upstream and downstream ends.
    tangents=[]
    for h,forward in [(ia,-1),(ib,1)]:
        e=np.r_[t[h],0.]
        start=np.r_[xy[h],-7.5]+(-8. if forward<0 else 1.0)*e
        arrow=pv.Arrow(start=start,direction=e,tip_length=.31,tip_radius=.175,shaft_radius=.041,scale=7.)
        g.add_mesh(arrow,color=INK,lighting=False)
        tangents.extend([start,start+7*e])
    pts=np.vstack([B.reshape(-1,3),np.array(tangents)])
    # Orthographic bounds of the actual geometry, leaving a clear margin.
    view=np.array([.83 if key=="a" else -.83,-1.08,1.16])
    view/=np.linalg.norm(view)
    side=np.cross(np.array([0.,0.,1.]),view)
    side/=np.linalg.norm(side)
    up=np.cross(view,side)
    frame=np.stack([side,up,view],axis=1)
    rel=pts@frame
    low,high=rel.min(axis=0),rel.max(axis=0)
    focus=frame@(.5*(low+high))
    size=1.075*max((high[0]-low[0])*1285/1780,high[1]-low[1])
    render(g,path,focus,view,size)
    with Image.open(path) as pic:
        image=np.asarray(pic.convert("RGB"))
        assert image[:2].min()>245 and image[-2:].min()>245 and image[:,:2].min()>245 and image[:,-2:].min()>245
    return dict(passage=key,section_numbers=[int(x+1) for x in which],arc_distances_mm=s[which],sha256=sha(path))


def figure(rep,folder):
    raw=folder/"flow_faces"
    raw.mkdir(exist_ok=True,parents=True)
    fig=new(160.,116.)
    summary=[]
    source=OUT/("sst_fine_"+rep)/"planes.npz"
    with np.load(source) as f:
        for j,key in enumerate("ab"):
            name=raw/(key+".png")
            summary.append(elbow(f,key,name))
            gc.collect()
            ax=fig.add_axes([.018+.5*j,.498,.467,.448])
            ax.imshow(Image.open(name).convert("RGB"),interpolation="none")
            ax.axis("off")
            panel(ax, "ab"[j], ["A     Second elbow","B     Final elbow"][j],y=1.005)
        for pos,key in enumerate("abc"):
            q,s,xy,t,u,j=branch(f,key)
            ax=fig.add_axes([.058+.318*pos,.159,.222,.307])
            cells=PolyCollection(q,facecolors=rgb(u[j])/255,linewidth=.075,edgecolors="face")
            ax.add_collection(cells)
            edge=q[-36:,1,:]
            ax.plot(*np.vstack([edge,edge[0]]).T,lw=.5,color=INK)
            ax.set(xlim=(-5.14,5.14),ylim=(-5.14,5.14),aspect="equal",xticks=[-5,0,5],yticks=[-5,0,5])
            ax.set_xlabel(r"$n$ (mm)",labelpad=.6)
            ax.tick_params(length=2,pad=1.5)
            if pos==0:ax.set_ylabel(r"$z+7.5$ (mm)")
            panel(ax,"cde"[pos],key.upper()+rf"    $s={s[j]:.1f}$ mm",y=1.02)
        cb=fig.colorbar(ScalarMappable(norm=NORM,cmap=CMAP),
            cax=fig.add_axes([.174,.065,.652,.024]),orientation="horizontal",
            ticks=[-.06,-.04,-.02,0.,.065,.13,.195,.26])
        cb.ax.tick_params(pad=1.2,length=2.)
        cb.set_label(r"Velocity along the passage (m s$^{-1}$)",labelpad=.5)
    fig.canvas.draw()
    bbox=fig.get_tightbbox(fig.canvas.get_renderer())
    assert bbox.x0>0 and bbox.y0>0 and bbox.x1<fig.get_figwidth() and bbox.y1<fig.get_figheight(),bbox
    save(fig,"reverse_flow",folder)
    return summary


if __name__=="__main__":
    secondary=ROOT/"review/appendix_b"
    a,b=figure("a",FIG),figure("b",secondary)
    assert sha(FIG/"reverse_flow.png")==sha(secondary/"reverse_flow.png")
    for p,q in zip(a,b):
        assert p["sha256"]==q["sha256"] and np.array_equal(p["arc_distances_mm"],q["arc_distances_mm"])
    write(OUT/"plot.json",dict(views=a,same_raster=True,pdf=sha(FIG/"reverse_flow.pdf")))
