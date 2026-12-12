"""Integrate the heat that individual sheets receive and deliver.
The CFD face order is discarded. Coordinates relate a physical location to its
sheet and slot. Coupled wall pairs are read on both sides of every contact.
"""
from pathlib import Path
import json
import sys
import math
import csv
import gc
import numpy as np
from scipy.spatial import cKDTree
from cff import Pair
from audit import ROOT,readj,write,table,sha
from model import sheet_widths

R = ROOT/'results'
W = ROOT/'work'
OUT = R/'interfaces'
HEIGHT = .115
WIDTH = .148


def near(a,b,tol=2.e-7):
    err = float(np.max(np.abs(np.asarray(a)-np.asarray(b))))
    if err>tol:
        raise ValueError((err,tol))
    return err


def faces(pair,name,zone):
    f=pair.face_values(name)
    bound=pair.ft[name]
    region=pair.ct[zone]
    c0=pair.m['faces/c0/1'][bound['start']:bound['stop']].astype(int)-1
    assert c0.min()>=region['start'] and c0.max()<region['stop'],(name,zone,c0.min(),c0.max(),region)
    f['q']=f['Q']/f['A']
    assert all(np.isfinite(v).all() for v in f.values())
    return f


def opposite(one,two,r=0.):
    dist,order=cKDTree(two['x']).query(one['x'])
    assert len(np.unique(order))==len(two['x'])==len(one['x']) and dist.max()<1.e-10
    near(one['A'],two['A'][order],1.e-13)
    raw=near(one['Q'],-two['Q'][order],1.e-9)
    # one is the receiving material for positive Q. A finite thermal resistance
    # gives a positive jump on the donor side. q has units W per square metre.
    dt=two['T'][order]-one['T']
    terr=near(dt,r*one['q'],1.e-6)
    return dt,raw,terr


def geometry(cfg):
    widths=sheet_widths(cfg['positions'],cfg['insert_width_mm'])
    end=15.-.5*sum(widths.values())
    left={}
    for i,thick in sorted(widths.items()):
        left[i]=end+i*28.
        end+=thick
    return [(i,left[i]*.001,t*.001) for i,t in sorted(widths.items())]


def subset(f,lo,hi):
    x=f['x'][:,0]
    mask=(x>=lo-1.e-9)&(x<=hi+1.e-9)
    keys={k:a[mask] for k,a in f.items()}
    assert len(keys['x'])>0
    return keys


def scalar(a):
    return float(math.fsum(a.ravel()))


def avg(f,key='T'):
    return np.average(f[key],weights=f['A'])


def extract(job):
    cfg=readj(W/job/'config.json')
    stats=readj(R/job/'summary.json')
    assert not stats['tests_failed']
    grid=readj(W/'mesh'/(cfg['mesh']+'.json'))
    nx,ny,nz=grid['settings'][-3:]
    gaps=geometry(cfg)
    contact=cfg.get('contact_thickness',{}).get('fin-foot',0.)
    if contact:
        mat=readj(W/job/'materials.json')['solid']['interface-material']
        assert mat['thermal_conductivity']['value']==1.
        data=readj(W/job/'boundaries.json')['wall']['fin-foot']['thermal']
        assert data['material']=='interface-material'
        assert data['wall_thickness']['value']==contact
    with Pair(W/job/'Channel3.cas.h5') as c:
        base=faces(c,'fin-foot','cap')
        sheet=faces(c,'fin-foot-shadow','spreaders')
        wall=faces(c,'cell-fin-shadow','spreaders')
        source=faces(c,'cell-fin','cells')
        top=faces(c,'fin-top','spreaders')
        flank=faces(c,'fin-flank','spreaders')
        direct=faces(c,'cell-base','cells')
        cap=faces(c,'cell-base-shadow','cap')
        dj,dh,er=opposite(base,sheet,contact)
        base['jump']=dj
        errors=[dh,er]
        for u,v in [(wall,source),(cap,direct)]:
            _,q,j=opposite(u,v)
            errors.extend([q,j])
        near(scalar(base['Q']),stats['qfin'],1.e-8)
        near(-scalar(direct['Q']),stats['qdirect'],1.e-8)
        near(scalar(source['A']),2.*WIDTH*HEIGHT*len(gaps),2.e-10)
        near(scalar(base['A']),WIDTH*sum(r[2] for r in gaps),2.e-11)
        near(scalar(direct['A']),WIDTH*.336,2.e-11)
        near(scalar(top['A']),scalar(base['A']),1.e-12)
        assert len(base['x'])==ny*2*len(gaps)
        assert len(wall['x'])==nz*ny*2*len(gaps)
        metrics=readj(W/job/'metrics.json')
        near(scalar(source['Q']),metrics['fin_Q']['cell-fin'],1.e-8)
        near(scalar(top['Q']),metrics['heat']['fin-top'],1.e-8)
        near(scalar(flank['Q']),metrics['heat']['fin-flank'],1.e-8)
        pairs=[]
        arrays={}
        yedge=np.linspace(-74.,74.,ny+1)
        xi=np.linspace(0.,1.,nz+1)
        zedge=115.*(xi-.38*np.sin(2*np.pi*xi)/(2*np.pi))
        mid=lambda x:.5*(x[1:]+x[:-1])
        for gap,lo,dx in gaps:
            hi=lo+dx
            feet=subset(base,lo,hi)
            part=subset(wall,lo,hi)
            sides=subset(flank,lo,hi)
            topface=subset(top,lo,hi)
            near(scalar(feet['A']),WIDTH*dx,1e-13)
            near(scalar(part['A']),2*WIDTH*HEIGHT,1e-12)
            near(scalar(sides['A']),2*HEIGHT*dx,1e-12)
            bsort=np.lexsort((feet['x'][:,1].round(10),feet['x'][:,0].round(10)))
            bxyz=feet['x'][bsort].reshape(2,ny,3)
            near(bxyz[:,:,1]*1000,mid(yedge)[None,:])
            near(bxyz[:,:,0],lo+dx*np.array([.25,.75])[:,None],1e-11)
            near(bxyz[:,:,2],0.,1.e-11)
            gsort=np.lexsort((part['x'][:,1].round(10),part['x'][:,2].round(10),part['x'][:,0].round(10)))
            xyz=part['x'][gsort].reshape(2,nz,ny,3)
            near(xyz[:,:,:,0],np.array([lo,hi])[:,None,None],1.e-11)
            near(xyz[:,:,:,1]*1000,mid(yedge)[None,None,:])
            near(xyz[:,:,:,2]*1000,mid(zedge)[None,:,None])
            aq=part['A'][gsort].reshape(2,nz,ny)
            q=part['q'][gsort].reshape(2,nz,ny)
            tf=part['T'][gsort].reshape(2,nz,ny)
            near(aq,np.diff(zedge)[None,:,None]*np.diff(yedge)[None,None,:]*1.e-6,1.e-12)
            qx=feet['q'][bsort].reshape(2,ny)
            aj=feet['jump'][bsort].reshape(2,ny)
            t=feet['T'][bsort].reshape(2,ny)
            hf=scalar(feet['Q'])
            cf=(aq*q).sum(axis=(1,2))
            side=-scalar(sides['Q'])
            roof=-scalar(topface['Q'])
            change=cf.sum()-side-roof-hf
            near(change,0.,2.e-6)
            near((qx*np.diff(yedge)[None,:]*dx*.0005).sum(),hf,1.e-8)
            near(np.average(aj),hf*contact/(WIDTH*dx),1.e-6)
            gain=scalar(part['Q'][part['Q']>0])
            loss=-scalar(part['Q'][part['Q']<0])
            near(gain-loss,cf.sum(),1e-8)
            record=dict(gap=gap,thickness_mm=1000.*dx,x_mm=500.*(lo+hi),left_in_W=cf[0],right_in_W=cf[1],
                    received_W=gain,returned_W=loss,to_top_W=roof,to_sides_W=side,to_plate_W=hf,
                    face_flux_min_W_m2=q.min(),face_flux_max_W_m2=q.max(),foot_flux_min_W_m2=qx.min(),
                    foot_flux_max_W_m2=qx.max(),foot_flux_mean_W_m2=hf/(WIDTH*dx),
                    plate_face_mean_K=avg(feet),sheet_face_mean_K=avg(feet)+avg(feet,'jump'),
                    jump_K=avg(feet,'jump'),balance_difference_W=change)
            pairs.append(record)
            for k,val in [('contact',q),('temperature',tf),('foot',qx),('base',t),('jump',aj)]:
                arrays[k+str(gap)]=val
        arrays.update(y=yedge,z=zedge,positions=np.asarray(cfg['positions']))
        out=dict(sheet_count=len(gaps),face_count=len(wall['A']),foot_count=len(base['A']),
           R_m2_K_W=contact,foot_W=scalar(base['Q']),direct_W=-scalar(direct['Q']),
           foot_area_m2=scalar(base['A']),foot_fraction=scalar(base['A'])/scalar(base['A'].sum()+direct['A'].sum()),
           total_in_W=scalar(wall['Q'][wall['Q']>0]),return_W=-scalar(wall['Q'][wall['Q']<0]),
           area_return_pct=100.*scalar(wall['A'][wall['Q']<0])/scalar(wall['A']),
           top_W=-scalar(top['Q']),lateral_W=-scalar(flank['Q']),
           mean_flux_foot=avg(base,'q'),mean_flux_direct=-avg(direct,'q'),
           mean_temperature_jump=avg(base,'jump'),min_jump=base['jump'].min(),max_jump=base['jump'].max(),
           min_foot=float(base['q'].min()),max_foot=float(base['q'].max()),
           min_side=float(wall['q'].min()),max_side=float(wall['q'].max()),
           max_paired_error=max(errors),largest_sheet_residual=max(abs(x['balance_difference_W']) for x in pairs))
        out['flux_ratio']=out['mean_flux_foot']/out['mean_flux_direct']
        near(out['total_in_W']-out['return_W']-out['top_W']-out['lateral_W'],out['foot_W'],1e-6)
        near(out['foot_W'],sum(v['to_plate_W'] for v in pairs),1.e-9)
        near(out['mean_temperature_jump'],out['mean_flux_foot']*contact,1e-6)
    dest=OUT/job
    dest.mkdir(parents=True,exist_ok=True)
    table(dest/'sheets.csv',pairs)
    write(dest/'aggregate.json',out)
    np.savez(dest/'surface.npz',**arrays)
    return out,pairs


def main(stem):
    stat=readj(R/'paired'/stem/'summary.json')
    if stat['failed_checks'] or stat['tests']!=stat['exact_groups']:
        raise ValueError('Review paired solution before using sheet data')
    a=extract(stem+'_a')
    gc.collect()
    b=extract(stem+'_b')
    gc.collect()
    assert a==b
    u,v=[OUT/(stem+'_'+rep) for rep in 'ab']
    with np.load(u/'surface.npz') as x,np.load(v/'surface.npz') as y:
        assert set(x.files)==set(y.files) and all(np.array_equal(x[k],y[k]) for k in x.files)
    assert sha(u/'sheets.csv')==sha(v/'sheets.csv')
    write(OUT/(stem+'.json'),a[0])
    print(stem,'sheet power W',a[0]['foot_W'],'reverse W',a[0]['return_W'],'plate jump K',a[0]['mean_temperature_jump'],
          'max error',a[0]['largest_sheet_residual'],flush=True)


if __name__=='__main__':
    for choice in sys.argv[1:]:main(choice)
