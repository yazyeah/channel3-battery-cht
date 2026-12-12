"""Longitudinal and horizontal sections and gain for the ideal-base limit."""
import csv,json
import numpy as np
from pathlib import Path
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from plates import ROOT,FIG,cm,new,save,plt,panel,COL,INK,MM
from ideal import Plane, OUT, AREA, L, W, H, AIR, controls
from audit import table,sha


def sections(n):
    lo,_,avg,_=controls()
    ideal,base=Plane(n,lo),Plane(n,avg)
    # All displayed maps sample the analytical solution. Use the actual
    # limiting peak height in the horizontal cut, including at z = 0.
    zstar=Plane(128,lo).metrics()['z_mm']/1000.
    x=np.linspace(-.5*L,.5*L,337)
    y=np.linspace(-.5*W,.5*W,149)
    z=np.linspace(0,H,116)
    m1=ideal.mid_plane(x,z)
    m2=base.mid_plane(x,z)
    cx=np.cos(np.outer(ideal.x,x))
    cy=np.cos(np.outer(y,ideal.y))
    p1=AIR+cy@ideal.z(zstar).T@cx
    p2=AIR+cy@base.z(zstar).T@cx
    red=(m2-m1)/(avg-lo)
    hp=(p2-p1)/(avg-lo)
    assert np.min(red)>0 and np.max(red)<1.+1.e-12
    assert np.allclose(red[0],1.)
    assert 0.431<np.min(hp)<np.max(hp)<.450
    for a in [m1,m2,p1,p2,red,hp]:
        assert np.max(abs(a-a[:,::-1]))<1.e-10
    assert np.max(abs(p1-p1[::-1,:]))<1.e-10 and np.argmax(p1)==74*337+168
    assert abs(p1.max()-Plane(n,lo).metrics()['peak_K'])<1.e-7
    return x*1000+183,y*1000,z*1000,[m1,red,p1,hp]


def make(folder,tag):
    n={'a':128,'b':96}[tag]
    x,y,z,maps=sections(n)
    f=new(160,86)
    draws=[
        ('a','Temperature at '+r'$y=0$',z,cm.lipari,(290.,380.),[290,320,350,380],[310,330,350,370],False),
        ('b','Base sensitivity at '+r'$y=0$',z,cm.devon_r,(.35,1.),[.4,.6,.8,1.],[.45,.6,.75,.9],True),
        ('c','Temperature at '+r'$z=92.8$ mm',y,cm.lipari,(376.,379.3),[376,377,378,379],[377,378,379],False),
        ('d','Base sensitivity at '+r'$z=92.8$ mm',y,cm.devon_r,(.43,.45),[.43,.44,.45],[.435,.44,.445],True)
    ]
    rows=[]
    for index,(key,name,v,cmap,lim,ticks,cl,sens) in enumerate(draws):
        data=maps[index]
        rows.append(dict(panel=key,smallest=data.min(),largest=data.max(),low=lim[0],high=lim[1],
                       n=len(x)*len(v),centre=data[len(v)//2,len(x)//2]))
        assert lim[0]-1.e-12<=data.min()<=data.max()<=lim[1]+1.e-12
        height=(v[-1]-v[0])/336.*.344*160./86.
        left=.067+(index%2)*.501
        bottom=.672 if index<2 else .157
        ax=f.add_axes([left,bottom,.344,height])
        cax=f.add_axes([left+.354,bottom,.010,height])
        norm=Normalize(*lim)
        back=ax.pcolormesh(x,v,data,cmap=cmap,norm=norm,shading='gouraud',rasterized=True)
        ax.contour(x,v,data,levels=cl,colors='white',linewidths=.45,alpha=.7)
        if index<2:
            ax.axhline(92.82231643,lw=.8,ls=(0,(2.,2.)),color=INK)
            ax.set_yticks([0,50,100])
            ax.set_ylabel(r'$z$ (mm)',labelpad=.6)
        else:
            ax.set_yticks([-60,0,60])
            ax.set_ylabel(r'$y$ (mm)',labelpad=.6)
        ax.set_xlim(15,351)
        ax.set_ylim(v[0],v[-1])
        ax.set_xticks([15,99,183,267,351])
        ax.set_xlabel(r'$x$ (mm)',labelpad=1.)
        ax.set_aspect('equal')
        ax.spines[['top','right']].set_visible(True)
        panel(ax,key,name,y=1.073 if index<2 else 1.05)
        cb=f.colorbar(back,cax=cax,ticks=ticks)
        cb.outline.set_linewidth(.45)
        cax.tick_params(length=2.,labelsize=7.6,pad=2)
        cax.text(.5,1.08 if index<2 else 1.056,r'$S_b$' if sens else r'$T$ (K)',transform=cax.transAxes,
                 ha='center',va='bottom',fontsize=8.4,color=INK)
    np.savez(OUT/('maps_'+tag+'.npz'),**{c:d for c,d in zip('abcd',maps)},x=x,y=y,z=z)
    table(OUT/('ranges_'+tag+'.csv'),rows)
    f.canvas.draw()
    box=f.get_tightbbox(f.canvas.get_renderer())
    assert box.x0>0. and box.y0>0. and box.x1<f.get_figwidth() and box.y1<f.get_figheight(),box
    save(f,'ideal',folder)


if __name__=='__main__':
    make(FIG,'a')
    make(ROOT/'review/appendix_b','b')
    maxima={}
    with np.load(OUT/'maps_a.npz') as a,np.load(OUT/'maps_b.npz') as b:
        for k in a.files:
            maxima[k]=float(abs(a[k]-b[k]).max())
    assert max(maxima.values())<2.e-5,maxima
    rec={'differences':maxima,'figure':sha(FIG/'ideal.pdf'),'summary':sha(OUT/'limits.csv')}
    (OUT/'field_check.json').write_text(json.dumps(rec,indent=2))
    print(maxima)
