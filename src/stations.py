"""Query the native wall faces in physical order and reconstruct cross-plane flow statistics."""
import sys,math,json
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from plates import Data,BRANCHES
from audit import table,write,readj,ROOT
import csv

def area2d(P):
    return np.sum(P[:,:,0]*np.roll(P[:,:,1],-1,axis=1)-P[:,:,1]*np.roll(P[:,:,0],-1,axis=1),axis=1)*.5

def wall_map(d,k,xyz=None):
    # The cyclic outer fluid edges are corners 1 and 2 of the last ring of quads.
    if xyz is None:xyz=d.mesh['nodes']
    prof=d.info['profiles'][k]
    n=d.info['settings'][0]
    s=np.array(prof['stations_mm'])
    nn=4*n
    ci=list(BRANCHES).index(k)
    conn=d.mesh['conn'+str(ci)].reshape(-1,d.nf,8)[:,-nn:,:][:,:,[1,2,6,5]]
    corners=xyz[conn]*.001
    centre=corners.mean(axis=2).reshape(-1,3)
    key='pipe-'+k+'__'
    dist,match=cKDTree(d.wall[key+'x']).query(centre)
    assert dist.max()<1.e-10 and len(match)==len(np.unique(match))==len(d.wall[key+'T'])
    ids=match.reshape(-1,nn)
    A=d.wall[key+'A'][ids]
    Q=d.wall[key+'Q'][ids]
    T=d.wall[key+'T'][ids]
    shear=np.linalg.norm(d.wall[key+'shear'][ids],axis=2)/A
    yp=d.wall[key+'yp'][ids] if key+'yp' in d.wall else np.full(T.shape,np.nan)
    alt=.5*np.linalg.norm(np.cross(corners[:,:,2]-corners[:,:,0],corners[:,:,3]-corners[:,:,1]),axis=-1)
    assert np.max(abs(alt-A))<1.e-14
    angles=(-135.+np.arange(nn)*360./nn+180)%360-180
    order=np.argsort(angles)
    a=angles[order]
    a=np.r_[a,a[-1]+360./nn]
    return dict(s=s,a=a,A=A[:,order],Q=Q[:,order],T=T[:,order],
                flux=(Q/A)[:,order],shear=shear[:,order],yp=yp[:,order],
                centre=centre.reshape(-1,nn,3)[:,order]*1e3)

def quantify(d,k,brick,wall):
    s,xy,v,idx=d.slabs(k)
    n=np.stack([-v[:,1],v[:,0]],axis=-1)
    area=area2d(d.uv)
    assert np.all(area>0) and abs(area.sum()-np.pi*25)<1e-8
    area/=area.sum()
    T=d.T[idx];U=d.vel[idx];mag=d.speed[idx];pres=d.p[idx]
    axial=np.einsum('scd,sd->sc',U[:,:,:2],v)
    cross=np.einsum('scd,sd->sc',U[:,:,:2],n)
    vertical=U[:,:,2]
    secondary=np.hypot(cross,vertical)
    assert np.max(abs(mag**2-axial**2-secondary**2))<1e-12
    axialmean=axial@area
    rms=np.sqrt((secondary**2)@area)
    section_kinetic=100*(secondary**2@area)/(mag**2@area)
    centres=d.centre
    imax=mag.argmax(axis=1)
    A,Q,flux=(wall[j] for j in ['A','Q','flux'])
    temp,yp,tau=(wall[j] for j in ['T','yp','shear'])
    st=wall['s']
    mw=A.sum(axis=1)
    qwall=Q.sum(axis=1)
    total=float(brick['Qwall'])
    mdot=float(brick['mdot'])
    assert abs(total-Q.sum())<1e-7
    assert abs(np.sum(flux*A)-total)<1e-7
    assert abs(np.average(temp,weights=A)-float(brick['wall_T_avg']))<1e-6
    portion=np.clip((100.-st[:-1])/np.diff(st),0,1)
    cpower=np.cumsum(qwall)
    rev=k in d.cfg.get('reverse','')
    if rev:
        portion=np.clip((st[1:]-(st[-1]-100.))/np.diff(st),0,1)
        cpower=np.cumsum(qwall[::-1])[::-1]
    q100=qwall@portion
    avg=lambda a:np.sum(a*A,axis=1)/mw
    where=np.unravel_index(flux.argmax(),flux.shape)
    idv=np.unravel_index(mag.argmax(),mag.shape)
    raw=dict(branch=k.upper(),length_mm=st[-1],heat_W=Q.sum(),mean_flux_W_m2=np.average(flux,weights=A),
             peak_flux_W_m2=flux.max(),min_flux_W_m2=flux.min(),peak_flux_mm=wall['centre'][where].tolist(),
             neg_W=Q[Q<0].sum(),neg_area_pc=100*A[Q<0].sum()/A.sum(),
             mean_shear_Pa=np.average(tau,weights=A),peak_shear_Pa=tau.max(),
             inner_wall_min_K=temp.min(),inner_wall_max_K=temp.max(),
             first100mm_W=q100,first100mm_fraction=q100/total,peak_speed=mag.max(),
             peak_s_mm=s[idv[0]],peak_n_mm=centres[idv[1],0],peak_z_mm=centres[idv[1],1]-7.5,
             worst_sweep_cross_rms=rms.max(),max_second_pct=section_kinetic.max(),max_sec_speed=secondary.max(),
             hydraulic_static_mW=float(brick['power_mW']),face_total_drop_Pa=float(brick['face_total_drop']))
    checks=readj(d.work/'metrics.json')
    assert abs(raw['peak_speed']-checks['vmax']['coolant-'+k])<1.e-8
    if 'mut' in d.data:
        vr=d.data['mut'][idx]/.00208
        raw.update(max_mut_ratio=vr.max(),mean_mut_ratio=np.average(vr,weights=d.data['vol'][idx]),
                   yplus_max=np.amax(yp),yplus_mean=np.average(yp,weights=A),yplus_lt1_pct=100*A[yp<1.].sum()/A.sum())
    rows=[]
    for i in range(len(s)):
        rec=dict(branch=k.upper(),slab=i+1,s_mm=s[i],x_mm=xy[i,0],y_mm=xy[i,1],
                 u_area_m_s=axialmean[i],Umax_m_s=mag[i].max(),Ucross_max=secondary[i].max(),
                 Ucross_rms=rms[i],cross_KE_pct=section_kinetic[i],
                 n_at_max_mm=centres[imax[i],0],z_at_max_mm=centres[imax[i],1]-7.5,
                 p_area_Pa=pres[i]@area,Tarea_K=T[i]@area,Tmin_K=T[i].min(),Tmax_K=T[i].max(),
                 Qincrement_W=qwall[i],Qcum_W=cpower[i],deltaT_Q_K=cpower[i]/(mdot*3281.),
                 Twall_K=avg(temp)[i],flux_mean_W_m2=qwall[i]/mw[i],flux_max_W_m2=flux[i].max(),
                 shear_mean_Pa=avg(tau)[i],shear_max_Pa=tau[i].max())
        if 'mut' in d.data:rec.update(yplus=avg(yp)[i],mut_ratio_area=vr[i]@area)
        rows.append(rec)
    assert abs(float(brick['Tmax'])-max(row['Tmax_K'] for row in rows))<1e-7
    return raw,rows

def run(job):
    d=Data(job)
    branches=list(csv.DictReader((d.path/'branches.csv').read_text().splitlines()))
    xyz=d.mesh['nodes']
    stats=[];stats_s=[];bend=[];maps={}
    for k,info in zip(BRANCHES,branches):
        assert k==info['branch'].lower()
        wall=wall_map(d,k,xyz)
        maps.update({k+'_'+key:val for key,val in wall.items()})
        raw,rows=quantify(d,k,info,wall)
        stats.append(raw);stats_s+=rows
        if k=='b':
            for i,s,p,v,idx in d.slices():
                row=rows[np.argmin(abs(np.array([r['s_mm'] for r in rows])-s))]
                assert abs(row['s_mm']-s)<.0001
                bend.append(dict(cut=i+1,**row))
    np.savez(d.work/'unwrapped.npz',**maps)
    write(d.path/'wall_stats.json',stats)
    table(d.path/'stations.csv',stats_s)
    table(d.path/'bend.csv',bend)
    d.close()
    print(job,[(r['branch'],round(r['peak_flux_W_m2'],1),round(r['mean_shear_Pa'],5),round(r['first100mm_fraction'],4)) for r in stats])
if __name__=='__main__':
    for j in sys.argv[1:]:run(j)

