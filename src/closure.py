"""Local and bulk SST/laminar differences on a common CHT mesh."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
from audit import ROOT,readj,write,table,sha
from plates import Data,FIG,INK,new,save,plt,panel,cm,BRANCHES
from matplotlib.collections import PolyCollection
import numpy as np
import math,sys
RES=ROOT/'results/verification'

def mid_plane(d):
    v=d.uv
    ids=np.flatnonzero((v[:,:,1].min(1)<0.)&(v[:,:,1].max(1)>0.))
    # These odd-core grids have no vertices on the mid plane, and symmetry places
    # the intersected hexes' volumetric centres there.
    assert np.max(abs(d.centre[ids,1]))<1.e-10
    uv=v[ids]
    q=np.roll(uv,-1,axis=1)
    i,j=np.nonzero(uv[:,:,1]*q[:,:,1]<0.)
    assert np.array_equal(i,np.arange(len(ids)).repeat(2))
    t=-uv[i,j,1]/(q[i,j,1]-uv[i,j,1])
    intersect=(uv[i,j,0]+t*(q[i,j,0]-uv[i,j,0])).reshape(-1,2)
    order=intersect.mean(1).argsort()
    ids=ids[order];limits=np.sort(intersect[order],axis=1)
    assert np.max(abs(limits[1:,0]-limits[:-1,1]))<1.e-10
    coords=np.r_[limits[:,0],limits[-1,1]]
    assert np.all(np.diff(coords)>0)
    polys=[];allids=[]
    for j,k in enumerate(BRANCHES):
        pr=d.info['profiles'][k]
        P=np.array(pr['centre_mm'])
        tangent=np.array(pr['tangent'])
        N=np.stack([-tangent[:,1],tangent[:,0]],-1)
        nodes=P[:,None,:]+N[:,None,:]*coords[None,:,None]
        points=np.stack([nodes[:-1,:-1],nodes[1:,:-1],nodes[1:,1:],nodes[:-1,1:]],axis=2).reshape(-1,4,2)
        _,_,_,blocks=d.slabs(k)
        selected=blocks[:,ids].ravel()
        assert len(points)==len(selected)
        assert np.max(abs(d.data['xyz'][selected,2]+7.5))<1.e-7
        # Cross-check the analytic intersection using the independently saved 3-D mesh.
        cube=d.mesh['nodes'][d.mesh['conn'+str(j)]].reshape(-1,d.nf,8,3)[:,ids].reshape(-1,8,3)
        matches=[]
        for offset in [0,4]:
            a=cube[:,offset:offset+4,:]
            b=np.roll(a,-1,axis=1)
            x,y=np.nonzero((a[:,:,2]+7.5)*(b[:,:,2]+7.5)<0.)
            kx=a[x,y,:];ky=b[x,y,:]
            t=(-7.5-kx[:,2])/(ky[:,2]-kx[:,2])
            hit=kx+t[:,None]*(ky-kx)
            matches.append(hit[:,:2].reshape(-1,2,2))
        cross=np.hstack(matches)
        err=np.linalg.norm(cross[:,:,None,:]-points[:,None,:,:],axis=-1).min(2).max()
        assert err<1.e-9,err
        polys.append(points);allids.append(selected)
    K=np.concatenate(polys);ids=np.concatenate(allids)
    area=np.sum(K[:,:,0]*np.roll(K[:,:,1],-1,axis=1)-K[:,:,1]*np.roll(K[:,:,0],-1,axis=1),axis=1)*.5
    assert np.min(area)>0
    return K,ids,area

def evaluate(rep,dest):
    a=Data('sst_fine_'+rep);b=Data('laminar_fine_'+rep)
    assert a.cfg['mesh']==b.cfg['mesh']=='fine'
    n=len(a.speed)
    assert n==a.stats['fluid_n']
    assert np.array_equal(a.data['xyz'],b.data['xyz']) and np.array_equal(a.data['vol'],b.data['vol'])
    grid,ids,area=mid_plane(a)
    print('horizontal section',len(ids),area.sum(),flush=True)
    source=ROOT/'work'/('native_fine_'+rep)
    native=readj(source/'scene_report.json')
    assert abs(area.sum()-native['areas']['slice-fluid-zm7p5']*1.e6)<.02
    vol=a.data['vol'][:n]
    xyz=a.data['xyz']
    fig=new(160.,69.)
    rows=[]
    for col,(label,delta,limit,ticks,unit) in enumerate([
           ('Speed',(a.speed-b.speed)*1.e3,40.,[-40,-20,0,20,40],'Speed difference (mm s$^{-1}$)'),
           ('Temperature',a.T[:n]-b.T[:n],.7,[-.7,-.35,0.,.35,.7],'Temperature difference (K)')]):
        v=delta[ids]
        maxi=int(np.argmax(abs(delta)))
        assert max(abs(v))<limit
        rms=float(np.sqrt(np.average(delta**2,weights=vol)))
        rms_b=math.sqrt(math.fsum(vol*delta*delta)/math.fsum(vol))
        assert abs(rms-rms_b)<1.e-10
        rows.append(dict(quantity=label,unit='mm/s' if col==0 else 'K',volume_rms=rms,
                         abs_peak=abs(delta[maxi]),lowest=delta.min(),highest=delta.max(),
                         x_mm=xyz[maxi,0],y_mm=xyz[maxi,1],z_mm=xyz[maxi,2],
                         area_mm2=area.sum(),mid_plane_min=v.min(),mid_plane_max=v.max()))
        x0=.076+.492*col
        ax=fig.add_axes([x0,.415,.416,.471])
        pc=PolyCollection(grid,array=v,cmap=cm.vik,rasterized=True,edgecolors='none',linewidths=0,
                          antialiaseds=False)
        pc.set_clim(-limit,limit)
        ax.add_collection(pc)
        for k in BRANCHES:
            pr=a.info['profiles'][k]
            t=np.array(pr['tangent'])
            left=np.column_stack([-t[:,1],t[:,0]])
            # Northern and southern outlines use actual intersected perimeter coordinates.
            r=np.max(abs(a.uv[:,:,0]))
            for sign in [-1.,1.]:
                edge=np.array(pr['centre_mm'])+sign*r*left
                ax.plot(*edge.T,color='#7D8C97',lw=.35,zorder=4)
        ax.set_aspect('equal',adjustable='box')
        ax.set(xlim=(0,361),ylim=(-79.,79.),xticks=[0,100,200,300],yticks=[-79,-40,0,40,79],
               xlabel='$x$ (mm)',ylabel='$y$ (mm)')
        panel(ax,'ab'[col],label+' at bore mid-height',y=1.089)
        cb=fig.add_axes([x0+.024,.184,.362,.035])
        key=fig.colorbar(pc,cax=cb,orientation='horizontal',ticks=ticks)
        key.set_label(unit,labelpad=1.6)
        key.ax.tick_params(length=2.1,labelsize=7.9)
    table(RES/f'closure_{rep}.csv',rows)
    save(fig,'closure',dest)
    a.close();b.close()
    return rows

def main():
    from PIL import Image
    copy=ROOT/'review'/'appendix_b'
    a=evaluate('a',FIG)
    if '--draft' in sys.argv:return
    b=evaluate('b',copy)
    assert a==b
    x,y=[p/'closure.png' for p in [FIG,copy]]
    assert np.array_equal(np.asarray(Image.open(x)),np.asarray(Image.open(y)))
    write(RES/'closure_image.json',dict(rows=a,image_a=sha(x),image_b=sha(y)))
if __name__=='__main__':main()