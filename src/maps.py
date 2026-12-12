"""Print-sized maps drawn from native boundary faces and matched fluid volumes."""
import sys
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from matplotlib.collections import PolyCollection
from matplotlib.ticker import MaxNLocator
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
from plates import Data,new,save,FIG,INK,COL,BRANCHES,panel,plt,cm
from audit import write,readj,table
import matplotlib as mpl

def extensions(a,clim):
    lo,hi=np.nanmin(a),np.nanmax(a)
    flag=(lo<clim[0])+2*(hi>clim[1])
    return ['neither','min','max','both'][int(flag)]

def boundaries(d,out,kind='flux'):
    wp=d.work/'unwrapped.npz'
    shell=np.load(wp)
    settings={'flux':('Heat flux into the coolant (kW m$^{-2}$)',cm.batlow,(0.,5.),1.e-3),
              'yp':('Wall $y^{+}$',cm.lapaz,(0.,.5),1.),
              'T':('Inner wall temperature (K)',cm.lajolla_r,(294.2,296.3),1.),
              'shear':('Wall shear stress (Pa)',cm.oslo_r,(0.,1.),1.)}
    title,cmap,clim,factor=settings[kind]
    if d.cfg.get('positions'):
        if kind=='flux':clim=(0.,7.5)
        elif kind=='T':clim=(294.,298.)
    all_data=np.concatenate([shell[k+'_'+kind] for k in BRANCHES])*factor
    ext=extensions(all_data,clim)
    fig=new(160,87)
    for j,k in enumerate(BRANCHES):
        a=fig.add_axes([.111,.742-.219*j,.874,.182])
        s=shell[k+'_s']
        angle=shell[k+'_a']
        q=shell[k+'_'+kind]*factor
        assert q.shape==(len(s)-1,len(angle)-1)
        pc=a.pcolormesh(s,angle,q.T,shading='flat',vmin=clim[0],vmax=clim[1],cmap=cmap,rasterized=True)
        a.set(ylim=(angle[0],angle[-1]),xlim=(0.,710.),
              yticks=[-90,0,90],xticks=np.arange(8)*100.)
        a.spines[['top','bottom','left','right']].set_visible(False)
        a.tick_params(length=1.65,labelsize=7.6)
        if j!=2:a.set_xticks([])
        if j==1:a.set_ylabel('Azimuth (°)',labelpad=2.5)
        if j==2:a.set_xlabel('Arc length from the inlet, $s$ (mm)')
        xp,xr,h=BRANCHES[k]
        radius=10.
        between=np.array([79-h-radius,xr-xp-2*radius,2*(h-radius),xr-xp-2*radius])
        turns=np.cumsum(between)+np.arange(4)*np.pi*radius/2
        for x in turns:
            a.plot([x,x+5*np.pi],[angle[-1]+9]*2,lw=2.2,color=INK,clip_on=False,solid_capstyle='butt')
        if j==0:
            for m,x in enumerate(turns):
                a.text(x+2.5*np.pi,angle[-1]+27,str(m+1),ha='center',va='bottom',fontsize=8.0)
        a.text(-.112,.51,k.upper(),transform=a.transAxes,ha='center',va='center',fontsize=9.5,weight='bold',color=COL[j])
    cax=fig.add_axes([.24,.109,.587,.032])
    cb=fig.colorbar(pc,cax=cax,orientation='horizontal',extend=ext)
    cb.ax.tick_params(labelsize=8,length=2.)
    cb.set_label(title)
    cb.ax.xaxis.set_major_locator(MaxNLocator(6))
    shell.close()
    save(fig,'unrolled_'+kind,out)

def ports(d,out):
    # Looking at the outlet plane from negative y. x points to the right and z up.
    assert not d.cfg.get('reverse')
    fig=new(160,101)
    uv=d.uv
    area=.5*np.abs(np.sum(uv[:,:,0]*np.roll(uv[:,:,1],-1,axis=1)-uv[:,:,1]*np.roll(uv[:,:,0],-1,axis=1),axis=1))*1.e-6
    fields={};rows=[]
    for j,k in enumerate(BRANCHES):
        x0=BRANCHES[k][0]
        sub='outlet-'+k+'__'
        xy=1000*d.wall[sub+'x'][:,[0,2]]-np.array([x0,-7.5])
        err,match=cKDTree(xy).query(d.centre)
        assert len(np.unique(match))==d.nf and err.max()<1.e-8
        A=d.wall[sub+'A'][match]
        assert np.max(abs(A-area))<1e-13
        flow=-d.wall[sub+'m'][match]
        vv=flow/1073.55/A
        T=d.wall[sub+'T'][match]
        row=dict(branch=k.upper(),m_kg_s=flow.sum(),Tbulk_K=np.average(T,weights=flow),Tmax_K=T.max(),
                 Tmin_K=T.min(),Tarea_K=np.average(T,weights=area),U_mean_m_s=np.average(vv,weights=area),
                 Umax_m_s=vv.max(),Umin_m_s=vv.min())
        assert np.isclose(row['U_mean_m_s'],d.cfg.get('velocities',[.128]*3)[j],atol=1e-9)
        assert np.isclose(row['Tbulk_K'],readj(d.work/'metrics.json')['port_temp']['outlet-'+k],atol=1e-7)
        rows.append(row)
        fields[k]=(vv,T)
    table(d.path/'outlets.csv',rows)
    for i,values in enumerate([('Outward normal velocity (m s$^{-1}$)',(0,.26),cm.batlow),
                        ('Outlet temperature (K)',(293.15,296.3) if not d.cfg.get('positions') else (293.15,298.),cm.lajolla_r)]):
        title,clim,cmap=values
        ext=extensions(np.stack([fields[k][i] for k in BRANCHES]),clim)
        for j,k in enumerate(BRANCHES):
            a=fig.add_axes([.056+.274*j,.553-.445*i,.238,.374])
            pc=PolyCollection(uv,array=fields[k][i],cmap=cmap,clim=clim,lw=.16,ec='face')
            a.add_collection(pc)
            a.set(xlim=(-5.1,5.1),ylim=(-5.1,5.1),aspect='equal',xticks=[-5,0,5],yticks=[-5,0,5])
            a.add_patch(plt.Circle((0,0),5.03,fill=False,color=INK,lw=.45))
            if not i:
                a.set_title('Outlet '+k.upper(),color=COL[j],weight='bold')
                a.set_xticklabels([])
            else:a.set_xlabel(f'$x-{BRANCHES[k][0]:g}$ (mm)')
            if j:a.set_yticklabels([])
            else:a.set_ylabel('$z+7.5$ (mm)')
        cax=fig.add_axes([.862,.578-.446*i,.018,.322])
        cb=fig.colorbar(pc,cax=cax,extend=ext)
        cb.set_label(title,fontsize=8.05,labelpad=4.)
        cb.ax.tick_params(labelsize=7.65)
        if not i:cb.set_ticks([0,.05,.10,.15,.20,.25])
        else:cb.ax.yaxis.set_major_locator(MaxNLocator(5))
    save(fig,'port_maps',out)
def cell_planes(d,out):
    assert not d.cfg.get('positions')
    nx,ny,nz=d.info['settings'][-3:]
    nx*=12
    ix=d.data['zone']==5
    xyz=d.data['xyz'][ix].reshape(nz,ny,nx,3)
    T=d.T[ix].reshape(nz,ny,nx)
    ims=np.unravel_index(np.argmax(T),T.shape)
    zz=xyz[ims[0],0,0,2]
    xedge=np.linspace(15,351,nx+1)
    yedge=np.linspace(-74,74,ny+1)
    def sort_face(label,field):
        face=d.wall[label+'__x'][:,:2]*1000.
        dist,m=cKDTree(face).query(xyz[0,:,:,:2].reshape(-1,2))
        assert len(np.unique(m))==nx*ny and dist.max()<1.e-5
        return d.wall[label+'__'+field][m].reshape(ny,nx)
    Tb=sort_face('cell-base','T')
    Tt=sort_face('cell-top','T')
    q=-sort_face('cell-base','Q')/sort_face('cell-base','A')
    hot=T[ims[0]]
    vals=[Tb,q,hot,Tt]
    config=[('Contact temperature','K',cm.lajolla_r,[294.4,296.4]),
            ('Downward heat flux','kW m$^{-2}$',cm.batlow,[1.68,1.88]),
            (f'Internal plane at $z={zz:.1f}$ mm','K',cm.lajolla_r,[376.,381.]),
            ('Top surface at $z=115$ mm','K',cm.lajolla_r,[372.,376.])]
    fig=new(160,121)
    for j,(title,u,cmap,lim) in enumerate(config):
        iy,ixx=divmod(j,2)
        left=.068+ixx*.472
        bottom=.643-iy*.467
        a=fig.add_axes([left,bottom,.437,.255])
        data=vals[j]/(1000. if j==1 else 1.)
        pc=a.pcolormesh(xedge,yedge,data,cmap=cmap,vmin=lim[0],vmax=lim[1],shading='flat',rasterized=True)
        for x in np.arange(43,351,28):a.axvline(x,color='white',alpha=.6,lw=.44)
        a.set(xlim=(15,351),ylim=(-74,74),xticks=[15,99,183,267,351],yticks=[-74,0,74],aspect='equal')
        if ixx:a.set_yticklabels([])
        else:a.set_ylabel('$y$ (mm)')
        a.tick_params(labelsize=7.6)
        panel(a,'abcd'[j],title,y=1.065)
        cax=fig.add_axes([left+.042,bottom-.077,.352,.019])
        cb=fig.colorbar(pc,cax=cax,orientation='horizontal',extend=extensions(data,lim))
        cb.set_label(u,fontsize=8.)
        cb.ax.tick_params(labelsize=7.4)
        cb.set_ticks(np.linspace(*lim,5 if j!=2 else 6))
    save(fig,'interfaces',out)
    checks=dict(height=float(zz),minima=[float(np.min(t)) for t in vals],
                maxima=[float(np.max(t)) for t in vals],means=[float(np.mean(t)) for t in vals])
    write(d.path/'map_limits.json',checks)
    assert abs(np.max(hot)-d.stats['t_peak'])<1.e-7
    assert abs(np.mean(q)*.336*.148-d.stats['qdirect'])<1.e-7

def run(job,out=FIG):
    d=Data(job)
    for key in ['flux','T','shear']+(['yp'] if 'mut' in d.data else []):
        boundaries(d,out,key)
    ports(d,out)
    if not d.cfg.get('positions'):cell_planes(d,out)
    d.close()
if __name__=='__main__':
    run(*sys.argv[1:])

