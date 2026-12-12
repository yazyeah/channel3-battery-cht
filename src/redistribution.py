"""Contrast fine-grid temperatures in matched cell material and on identical wet faces.

The battery moves as sheets enter the gaps. For each cell, compare its local (x,y,z)
coordinates to those in the original cell. The coolant mesh remains fixed in space.
"""
from pathlib import Path
import csv
import hashlib
import gzip
import sys
import os
os.environ['OPENBLAS_NUM_THREADS']='1'

import numpy as np
from audit import ROOT,readj,write,sha,table
from cff import Pair
from variant_fields import extract

R=ROOT/'results'
W=ROOT/'work'
V=ROOT/'viewer'
SKINS=R/'wet_changes'
OPTIONS=[('fin_fine_even',1),('fin_fine_thick4',4)]


def raw(stem,rep):
    from atlas_data import surfaces
    assert not readj(R/'paired'/stem/'summary.json')['failed_checks']
    job=stem+'_'+rep
    with Pair(W/job/'Channel3.cas.h5') as file:
        wall,values=surfaces(file,['pipe-a','pipe-b','pipe-c'],True)
    info,cubes=extract(job,cube=True)
    return info,cubes,wall,values['wt'],values['q']


def packed(key):
    return np.frombuffer(gzip.decompress((ROOT/'docs/fields'/(key+'.pack')).read_bytes()),dtype='<f8')


def restore(stem,mm):
    db=readj(V/'variants.json')
    case=next(it for it in db if it['study']==stem)
    ny=case['layers']
    nx=len(case['owner'])
    nz=len(case['z'])-1
    cube=packed('stacks')[case['offset']:case['offset']+ny*nx*nz].reshape(ny,nx,nz)
    wall=packed('wall').reshape(-1,4,3)
    field='wt'+str(mm) if mm else 'wt'
    flux='q'+str(mm) if mm else 'q'
    return case,cube,wall,packed(field),packed(flux)


def compute(first,second,mm):
    ref,Rcube,w0,t0,q0=first
    alt,Ccube,w1,t1,q1=second
    labels=np.array(alt['owner'])
    n=len(ref['owner'])
    assert np.array_equal(w0,w1)
    assert np.array_equal(labels[labels>0],ref['owner'])
    assert np.array_equal(alt['z'],ref['z']) and Ccube.shape[0]==Rcube.shape[0]
    assert alt['gaps']==[1,3,5,7,9,11] and alt['widths']==[float(mm)]*6
    assert np.max(abs(np.diff(ref['edges'])-np.diff(alt['edges'])[labels>0]))<1.e-9
    x=np.array(ref['edges'])
    y=np.linspace(-74.,74.,Ccube.shape[0]+1)
    z=np.array(ref['z'])
    vol=np.diff(x)[None,:,None]*np.diff(y)[:,None,None]*np.diff(z)[None,None,:]
    assert abs(vol.sum()*1.e-9-12*.028*.148*.115)<1.e-12
    delta=Ccube[:,labels>0,:]-Rcube
    assert abs((alt['mean']-ref['mean'])-np.average(delta,weights=vol))<1.e-6
    shifts=[]
    for i in range(1,13):
        sel=np.array(ref['owner'])==i
        to=labels==i
        a=np.flatnonzero(sel)[0];b=np.flatnonzero(to)[0]
        assert np.ptp(np.asarray(alt['edges'])[np.flatnonzero(to)]-x[np.flatnonzero(sel)])<1e-8
        dx=alt['edges'][b]-x[a]
        shifts.append(float(dx))
        assert abs(alt['means'][i-1]-ref['means'][i-1]-np.average(delta[:,sel,:],weights=vol[:,sel,:]))<1e-6
    # Independent derivation of mesh face areas by diagonal products.
    m=w0
    size=.5e-6*np.linalg.norm(np.cross(m[:,2]-m[:,0],m[:,3]-m[:,1]),axis=1)
    assert size.min()>0
    for f,h in [(q0,ref),(q1,alt)]:
        assert abs(size@f*1000-h['q'])<1.e-6
    dt=t1-t0
    dq=q1-q0
    assert dt.min()>0
    assert abs(size@dq*1000-(alt['q']-ref['q']))<1.e-6
    record=dict(mm=mm,temperature='wt'+str(mm),flux='q'+str(mm),
        shift_mm=shifts,cell_min_K=delta.min(),cell_max_K=delta.max(),cell_mean_K=np.average(delta,weights=vol),
        cooled_pct=100.*vol[delta<0].sum()/vol.sum(),n_faces=len(q1),n_solid=delta.size,
        area_m2=size.sum(),wall_mean_K=np.average(dt,weights=size),wall_min_K=dt.min(),wall_max_K=dt.max(),
        T_min_K=t1.min()+293.15,T_max_K=t1.max()+293.15,
        peak_q=q1.max(),minimum_q=q1.min(),q_mean=np.average(dq,weights=size),
        dq_min=dq.min(),dq_max=dq.max(),wall_gained_pct=100.*size[dq>0].sum()/size.sum(),
        total_W=alt['q'],extra_W=alt['q']-ref['q'])
    assert record['n_solid']==107712 and record['n_faces']==46728 and n==72
    return record,(x,y,z),delta,dt


def publish(rep,add,w0,t0,q0):
    """Export exact surface values aligned with the existing interactive mesh."""
    variants=readj(V/'variants.json')
    selected=[item['study'] for item in variants]
    studies=[]
    for stem,mm in OPTIONS:
        if stem not in selected:continue
        released=not (R/'paired'/stem/'summary.json').is_file()
        first=restore('sst_fine',0) if released else raw('sst_fine',rep)
        second=restore(stem,mm) if released else raw(stem,rep)
        for actual,base in zip(first[2:],(w0,t0,q0),strict=True):
            assert np.array_equal(actual,base)
        result,_,_,_=compute(first,second,mm)
        add(result['temperature'],second[3])
        add(result['flux'],second[4])
        if released:
            ref=readj(ROOT/'data/design/wet.json')
            match=next(x for x in ref if x['mm']==mm)
            for key in result:
                if isinstance(result[key],(float,np.floating)):
                    assert abs(match[key]-result[key])<1.e-7
            result=match
        studies.append(result)
    if studies:
        SKINS.mkdir(exist_ok=True,parents=True)
        write(SKINS/('values_'+rep+'.json'),studies)
    return studies


def slices(axes,delta):
    import pyvista as pv
    x,y,z=axes
    grid=pv.RectilinearGrid(x,y,z)
    y0,x0,z0=grid.cell_centers().points.T[[1,0,2]]
    expected=np.array(np.meshgrid(*(.5*(t[1:]+t[:-1]) for t in (z,y,x)),indexing='ij')).reshape(3,-1).T
    assert abs(expected-grid.cell_centers().points[:,::-1]).max()<1.e-8
    grid.cell_data['change']=delta.transpose(2,0,1).ravel()
    # Remove the front half of interior cells down to the lower quarter.
    mask=(x0<71.)|(x0>295.)|(y0>=0.)|(z0<27.)
    shown=grid.extract_cells(mask)
    assert np.array_equal(shown.cell_data['change'],grid.cell_data['change'][mask])
    skin=shown.extract_surface(algorithm='dataset_surface')
    assert np.isfinite(skin.cell_data['change']).all()
    return skin


def plot_data(base,items,folder):
    from volumes import plotter,render,coloured
    from plates import cm
    import pyvista as pv
    from matplotlib.colors import ListedColormap
    folder.mkdir(parents=True,exist_ok=True)
    wall=base[2].reshape(-1,4,3)
    n=len(wall)
    faces=np.column_stack([np.full(n,4),np.arange(n*4).reshape(-1,4)]).ravel()
    surf=pv.PolyData(wall.reshape(-1,3),faces)
    assert np.allclose(surf.cell_centers().points,wall.mean(axis=1),rtol=0,atol=1.e-7)
    blue=ListedColormap(cm.oslo(np.linspace(.06,.95,256)))
    red=ListedColormap(cm.lajolla_r(np.linspace(.06,.98,256)))
    limits=[(-80.,2.),(.4,2.)]
    assert len(items)==2
    for j,(_,axes,change,dt) in enumerate(items):
        body=slices(axes,change)
        p=plotter(2296,1300)
        assert change.min()>limits[0][0] and change.max()<limits[0][1]
        info=coloured(p,body,body.cell_data['change'],blue,limits[0])
        assert not info['below']+info['above']
        line=body.extract_feature_edges(feature_angle=60.,boundary_edges=True,non_manifold_edges=False,
                                       feature_edges=True,manifold_edges=False)
        p.add_mesh(line,color='#192f44',line_width=1.6,lighting=False)
        # The upper surface is retained on the positive-y half of all twelve cells.
        for boundary in axes[0][6:-1:6]:
            a=0 if 71.<=boundary<=295. else -74.
            p.add_lines(np.array([[boundary,a,115.015],[boundary,74.,115.015]]),
                        color='#203044',width=1.65)
        render(p,folder/f'solid{j}.png',[183,0,53.],[-.47,-1.5,.63],244.)
        p=plotter(2296,1180)
        info=coloured(p,surf.copy(),dt,red,limits[1])
        assert not info['below']+info['above'],info
        render(p,folder/f'wall{j}.png',[180,1,-7.5],[-.28,-1.19,2.67],230.)
    return [blue,red],limits


def plate(folder,cmaps,limits,items,out):
    from PIL import Image
    from plates import new,save,panel,INK
    from matplotlib.colors import Normalize
    from matplotlib.cm import ScalarMappable
    fig=new(160,111)
    records=[]
    for i,tag in enumerate(['solid','wall']):
        for j,(item,*_) in enumerate(items):
            ax=fig.add_axes([.009+j*.502,.589-i*.494,.479,.362])
            pic=folder/f'{tag}{j}.png'
            image=Image.open(pic).convert('RGB')
            data=np.asarray(image)
            y,x=np.where(np.any(data!=255,axis=-1))
            limits_px=(x.min(),data.shape[1]-x.max(),y.min(),data.shape[0]-y.max())
            assert min(limits_px)>3,(pic,limits_px)
            ax.imshow(image,interpolation='none')
            ax.axis('off')
            text=['Cells','Wetted walls'][i]+', '+str(item['mm'])+' mm sheets'
            panel(ax,'abcd'[2*i+j],text,.01,1.003)
            records.append(dict(frame=pic.name,sha256=sha(pic),margin_px=list(map(int,limits_px))))
        cbax=fig.add_axes([.489,.538-i*.494,.453,.022])
        bar=fig.colorbar(ScalarMappable(norm=Normalize(*limits[i]),cmap=cmaps[i]),cax=cbax,
                         orientation='horizontal',ticks=[[-80,-60,-40,-20,0],[.4,.8,1.2,1.6,2.]][i])
        bar.ax.tick_params(length=2.4,pad=1.4,labelsize=8)
        bar.outline.set_visible(False)
        fig.text(.469,.549-i*.494,['Change in cell temperature (K)','Change in wall temperature (K)'][i],
                 ha='right',va='center',fontsize=8.8,color=INK)
    fig.canvas.draw()
    renderer=fig.canvas.get_renderer()
    boxes=[ax.get_tightbbox(renderer) for ax in fig.axes]
    bb=fig.get_tightbbox(renderer)
    assert bb.x0>=0 and bb.y0>=0 and bb.x1<fig.get_figwidth() and bb.y1<fig.get_figheight(),bb
    assert min(boxes[3].y0,boxes[4].y0)>boxes[5].y1+2
    assert min(boxes[0].y0,boxes[1].y0)>boxes[2].y1+2
    assert boxes[2].y0>max(boxes[3].y1,boxes[4].y1)+2
    save(fig,'redistribution',out)
    return records


def run(mode):
    public=mode=='--released'
    trial=mode=='--preview'
    store=ROOT/'review'/'spatial_trials' if trial else SKINS
    store.mkdir(exist_ok=True,parents=True)
    def one(rep):
        current=restore('sst_fine',0) if public else raw('sst_fine',rep)
        selected=OPTIONS[:1] if trial else OPTIONS
        if public:
            supplied={r['mm'] for r in readj(ROOT/'data/design/wet.json')}
            selected=[q for q in OPTIONS if q[1] in supplied]
            assert selected and len(selected)==len(supplied)
        details=[compute(current,restore(stem,mm) if public else raw(stem,rep),mm) for stem,mm in selected]
        folder=store/rep
        if public and len(details)<len(OPTIONS):
            folder.mkdir(parents=True,exist_ok=True)
            table(folder/'metrics.csv',[v[0] for v in details])
            print('All available measurements recomputed. The paired thickness figure requires both designs.')
            return [v[0] for v in details],[],None
        if trial:details=details+details
        cmaps,limits=plot_data(current,details,folder)
        out=folder if trial or rep=='b' or public else ROOT/'report/figures'
        records=plate(folder,cmaps,limits,details,out)
        for item,*_ in details:print(item['mm'],item['cell_min_K'],item['cell_max_K'],item['cooled_pct'],item['wall_mean_K'])
        table(folder/'metrics.csv',[v[0] for v in details])
        return [v[0] for v in details],records,sha(out/'redistribution.png')
    a=one('a')
    if not public:
        b=one('b')
        assert a==b
        write(store/'measurements.json',dict(rows=a[0],images=a[1],plot=a[2]))
        print('Matched all views and integral results.')
    else:
        assert a[0]==readj(ROOT/'data/design/wet.json')
        print('Computed from distributed solid and wetted-wall values.')


if __name__=='__main__':
    run(sys.argv[1] if len(sys.argv)>1 else '')
