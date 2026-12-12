"""Native grid thresholds, represented as three subsets of the same physical volume."""
from pathlib import Path
import gc,json
from PIL import Image
import pyvista as pv
import numpy as np
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
from audit import ROOT,sha,readj,write
from plates import FIG,cm,panel,new,save,INK
from volumes import coloured,plotter,render,poly,block

V=ROOT/'results/verification'
expected=readj(V/'interior_ui.json')['threshold']
levels=[373.15,378.,380.]
clim=(373.,381.)
colours=cm.lajolla_r


def image(points,conn,T,level,folder):
    mask=T>level
    grid=poly(points,conn[mask],True)
    grid.cell_data['temperature']=T[mask]
    skin=grid.extract_surface(algorithm='dataset_surface')
    target=next(q for q in expected if q['parameter']==level)
    assert skin.n_cells==target['faces'] and mask.sum()==target['count']
    assert abs(skin.area-target['skinArea'])<1.e-3
    assert abs(grid.volume-target['volume'])<1.e-3
    assert abs(np.average(T[mask],weights=grid.compute_cell_sizes()['Volume'])-target['mean'])<1.e-6
    p=plotter(1610,1074)
    record=coloured(p,skin,skin.cell_data['temperature'],colours,clim)
    assert not record['below'] and not record['above']
    cage=pv.Box(bounds=(15.,351.,-74.,74.,0.,115.)).outline()
    p.add_mesh(cage,lighting=False,color='#617589',line_width=1.9)
    trace=pv.read(str(ROOT/'work/cad/display/plate.stl'))
    trace.points[:,:2]*=-1
    trace.points[:,0]+=29.
    trace=trace.clean(tolerance=.00005,absolute=True).compute_normals(split_vertices=True,feature_angle=30.,auto_orient_normals=True)
    block(p,trace,'#D4DDE0',False)
    name=folder/('T'+str(int(level))+'.png')
    render(p,name,[183.,0.,51.],[-.61,-1.31,.77],296.)
    with Image.open(name) as f:
        r=np.asarray(f.convert('RGB'))
        assert r[:2].min()>241 and r[-2:].min()>241 and r[:,:2].min()>241 and r[:,-2:].min()>241
    record.update(key=level,count=int(mask.sum()),volume_mm3=grid.volume,face_area_mm2=skin.area,sha256=sha(name))
    return record


def contours(rep,folder):
    folder=Path(folder)
    raw=folder/'thresholds_3d'
    raw.mkdir(exist_ok=True,parents=True)
    with np.load(ROOT/'work/mesh/fine.npz') as mesh, np.load(ROOT/('work/sst_fine_'+rep+'/mapped.npz')) as field:
        points=mesh['nodes']
        conn=mesh['conn5']
        selected=field['zone']==5
        T=field['T'][selected]
        assert np.max(abs(field['xyz'][selected]-points[conn].mean(axis=1)))<2.e-6
        records=[]
        for theta in levels:
            r=image(points,conn,T,theta,raw)
            print(rep,r['key'],r['count'],r['n_cells'],r['volume_mm3'],r['sha256'][:12],flush=True)
            records.append(r)
            gc.collect()
    write(raw/'information.json',records)
    fig=new(160.,55.)
    for i,th in enumerate(levels):
        ax=fig.add_axes([.004+.3333*i,.298,.325,.626])
        ax.imshow(Image.open(raw/('T'+str(int(th))+'.png')).convert('RGB'),interpolation='none')
        ax.axis('off')
        panel(ax,'abc'[i],r'$T > '+str(th).rstrip('0').rstrip('.')+r'$ K',y=1.01)
    bar=fig.add_axes([.224,.196,.552,.044])
    cb=fig.colorbar(ScalarMappable(cmap=colours,norm=Normalize(*clim)),cax=bar,orientation='horizontal',ticks=[373,375,377,379,381])
    cb.set_label('Cell temperature (K)',labelpad=.4)
    cb.ax.tick_params(length=2.,pad=1.)
    fig.canvas.draw()
    box=fig.get_tightbbox(fig.canvas.get_renderer())
    assert box.x0>=0 and box.y0>=0 and box.x1<=fig.get_figwidth() and box.y1<=fig.get_figheight(),box
    save(fig,'thresholds',folder)
    return records


if __name__=='__main__':
    a=contours('a',FIG)
    bdir=ROOT/'review/appendix_b'
    b=contours('b',bdir)
    assert a==b
    assert sha(FIG/'thresholds.png')==sha(bdir/'thresholds.png')
    write(V/'isovolumes.json',dict(records=a,figure=sha(FIG/'thresholds.pdf'),matched=True))
