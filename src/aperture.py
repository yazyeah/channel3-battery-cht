"""Spatial averaging on the five exposed cell surfaces of the reference module.

No sensor thermal model is imposed. A square patch averages the computed face
field, with overlap integrated exactly on each planar finite-volume face.
"""
from pathlib import Path
import sys,csv,json
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from matplotlib.colors import LogNorm
from matplotlib.patches import Rectangle
from matplotlib.cm import ScalarMappable
from plates import ROOT,new,save,cm,INK,FIG
from audit import readj,table,sha,write

OUT=ROOT/'results/thermometry'
PAIRS=(('cell-flank',1,-74.),('cell-flank',1,74.),
       ('cell-end',0,15.),('cell-end',0,351.),('cell-top',2,115.))
LIMITS=((15.,351.),(-74.,74.),(0.,115.))
WIDTH=(12,24,40)


def order_edges(c,lo,hi):
    # For independent reconstruction, each next edge is fixed by the
    # previous edge and the centre of its rectangular face.
    e=[lo]
    for element in c:e.append(2.*element-e[-1])
    assert abs(hi-e[-1])<1.e-6 and min(np.diff(e))>0
    e[-1]=hi
    out=np.around(e,8)
    out[out==0]=0.
    return out


def arrange(data,name,axis,plane):
    sel=np.isclose(data['x'][:,axis]*1000,plane,rtol=0,atol=1.e-7)
    uv=[i for i in range(3) if i!=axis]
    centre=data['x'][sel][:,uv]*1000
    raw=np.around(centre,9)
    u,v=[np.unique(t) for t in raw.T]
    temp=data['T'][sel]
    size=data['A'][sel]*1.e6
    du,dv=[np.searchsorted(c,r) for c,r in zip([u,v],raw.T)]
    assert len(np.unique(dv*len(u)+du))==len(u)*len(v)==len(du)
    if 'nodes' in data:
        points=data['nodes'][sel][:,:,uv]*1.e3
        x,y=[np.unique(np.round(points[:,:,i],8)) for i in [0,1]]
        for edges in (x,y):edges[edges==0]=0.
        assert len(x)==len(u)+1 and len(y)==len(v)+1
        for i,j in enumerate([x,y]):
            assert np.max(abs((j[:-1]+j[1:])/2.-[u,v][i]))<1.e-6
    else:
        # Keep the unrounded face centroids for the recurrence. Rounding
        # each centre first would accumulate error in the reconstructed edges.
        means=[np.bincount(d,weights=t)/np.bincount(d) for d,t in zip([du,dv],centre.T)]
        x,y=[order_edges(c,*LIMITS[k]) for c,k in zip(means,uv)]
    T=np.full((len(y)-1,len(x)-1),np.nan)
    T[dv,du]=temp
    A=np.outer(np.diff(y),np.diff(x))
    assert np.isfinite(T).all()
    assert np.max(abs(A[dv,du]-size))<1.e-5
    assert abs(np.sum(A)-np.sum(size))<1.e-5
    assert abs(np.sum(T*A)/A.sum()-np.average(temp,weights=size))<1.e-7
    return dict(name=name,plane=plane,axis=axis,u=x.tolist(),v=y.tolist(),T=T.tolist())


def extract(rep):
    geom=[]
    job='sst_fine_'+rep
    base=ROOT/'work'/job
    if rep=='a':
        from cff import Pair
        with Pair(base/'Channel3.cas.h5') as f:
            for name,axis,plane in PAIRS:
                vals=f.face_values(name)
                _,_,(n,node)=f.surface(name)
                assert (n==4).all()
                vals['nodes']=f.nodes[node.reshape(-1,4)]
                geom.append(arrange(vals,name,axis,plane))
    else:
        with np.load(base/'walls.npz') as store:
            for name,axis,plane in PAIRS:
                geom.append(arrange({q:store[name+'__'+q] for q in ['x','A','T']},name,axis,plane))
    ref=readj(ROOT/'results'/job/'summary.json')
    assert ref['tests_failed']==0
    return dict(reference_peak_K=ref['t_peak'],walls=geom)


def knots(e,w):
    # Overlap is affine between successive edge crossings in each direction.
    # Its maximum in a rectangle is at one of its four corners.
    left=e[0]+w/2
    right=e[-1]-w/2
    return np.unique(np.clip(np.r_[e-w/2,e+w/2],left,right))


def weights(e,s,w):
    right=np.minimum(e[None,1:],(s+w/2)[:,None])
    left=np.maximum(e[None,:-1],(s-w/2)[:,None])
    a=np.maximum(right-left,0.)
    assert np.max(abs(a.sum(1)-w))<1.e-10
    return a/w


def via_integral(x,y,u,v,T,w):
    """Alternative formulation using cumulative power and corner samples."""
    total=np.cumsum(np.cumsum(T*np.outer(np.diff(y),np.diff(x)),axis=0),axis=1)
    F=RegularGridInterpolator((y,x),np.pad(total,((1,0),(1,0))),method='linear')
    g,h=np.meshgrid(u,v)
    def corner(p,q):
        return F((np.clip(h+q*w/2,y[0],y[-1]),np.clip(g+p*w/2,x[0],x[-1])))
    return (corner(1,1)-corner(1,-1)-corner(-1,1)+corner(-1,-1))/(w*w)


def evaluate(walls):
    top=walls['reference_peak_K']
    rows=[]
    worst=0.
    for i,item in enumerate(walls['walls']):
        x,y,T=[np.array(item[q]) for q in ('u','v','T')]
        area=np.outer(np.diff(y),np.diff(x))
        assert T.max()<top and T.shape==area.shape
        row=dict(surface=i+1,face=item['name'],normal='xyz'[item['axis']],plane_mm=item['plane'],
                 face_max_K=T.max(),mean_K=np.average(T,weights=area),area_mm2=area.sum())
        for w in WIDTH:
            u=knots(x,w)
            v=knots(y,w)
            patch=weights(y,v,w)@T@weights(x,u,w).T
            integral=via_integral(x,y,u,v,T,w)
            h,g=np.unravel_index(np.argmax(patch),patch.shape)
            a,b=np.unravel_index(np.argmax(integral),integral.shape)
            worst=max(worst,np.max(abs(integral-patch)))
            assert worst<2.e-8,worst
            assert abs(u[g]-u[b])+abs(v[h]-v[a])<1.e-5
            assert patch.max()<=T.max()+1.e-10
            row.update({f'T{w}_K':patch.max(),f'gap{w}_K':top-patch.max(),
                        f'u{w}_mm':u[g],f'v{w}_mm':v[h]})
        rows.append(row)
    print('Largest difference between spatial integration methods (K)',worst)
    return rows


def draw(data,rows,dest):
    f=new(166,110)
    scale=.207
    cmap=cm.lajolla_r
    norm=LogNorm(.90,90.)
    # One mm of geometry has the same length in each of the five physical planes.
    rects=[(6,77),(6,42),(87,77),(128,77),(6,4)]
    for i,(item,r,(left,bottom)) in enumerate(zip(data['walls'],rows,rects)):
        x,y,T=[np.array(item[q]) for q in ('u','v','T')]
        gap=data['reference_peak_K']-T
        assert gap.min()>=norm.vmin and gap.max()<=norm.vmax
        width=(x[-1]-x[0])*scale
        height=(y[-1]-y[0])*scale
        ax=f.add_axes([left/166,bottom/110,width/166,height/110])
        ax.pcolormesh(x,y,gap,norm=norm,cmap=cmap,rasterized=True,antialiased=False)
        for w,colour,dash in [(40,'white','-'),(12,'#112E44','-')]:
            for col,t in [(INK,1.24), (colour,.77)]:
                ax.add_patch(Rectangle((r[f'u{w}_mm']-w/2,r[f'v{w}_mm']-w/2),w,w,
                             fill=False,ec=col,ls=dash,lw=t,clip_on=False))
        title=['Side, $y=-74$ mm','Side, $y=74$ mm','End, $x=15$ mm','End, $x=351$ mm','Top, $z=115$ mm'][i]
        ax.text(0,1.063,r'$\mathbf{'+chr(97+i)+'}$   '+title,transform=ax.transAxes,ha='left',va='bottom',size=8.8)
        ax.set_xlim(x[0],x[-1])
        ax.set_ylim(y[0],y[-1])
        ax.spines[:].set_visible(True)
        ax.set(xticks=[],yticks=[])
    # Physical orientation and dimensions are given separately from the colour scale.
    f.text(87/166,62/110,'Temperature deficit (K)',ha='left',va='center',size=9)
    bar=f.add_axes([87/166,54/110,71/166,3/110])
    cb=f.colorbar(ScalarMappable(norm=norm,cmap=cmap),cax=bar,orientation='horizontal')
    cb.set_ticks([1.,2.,5.,10.,20.,50.,90.],labels=['1','2','5','10','20','50','90'])
    cb.ax.minorticks_off()
    cb.ax.tick_params(labelsize=8,pad=1.6,length=2.4)
    cb.outline.set_linewidth(.5)
    f.text(87/166,32/110,'Square averaging area',ha='left',va='center',weight='bold',size=8.7)
    for w,X,label,colour in [(12,87,'12 mm',INK),(40,122,'40 mm','#ffffff')]:
        W=w*scale
        f.add_artist(Rectangle((X/166,(17-W/2)/110),W/166,W/110,fill=False,transform=f.transFigure,ec=INK,lw=.95))
        f.text((X+W+2)/166,17/110,label,ha='left',va='center',size=8.3)
    f.text(87/166,6/110,'All surfaces at the same scale',ha='left',va='center',size=8.4)
    f.canvas.draw()
    bounds=f.get_tightbbox(f.canvas.get_renderer())
    assert bounds.x0>0 and bounds.y0>0 and bounds.x1<f.get_figwidth() and bounds.y1<f.get_figheight(),bounds
    save(f,'apertures',dest)


def main():
    if '--released' in sys.argv:
        source=ROOT/'data/thermometry'
        data=readj(source/'faces.json')
        rows=evaluate(data)
        orig=list(csv.DictReader((source/'locations.csv').read_text().splitlines()))
        assert len(rows)==len(orig)
        for x,y in zip(rows,orig):
            assert set(x)==set(y)
            for k,v in x.items():
                if isinstance(v,str):assert v==y[k]
                else:assert abs(v-float(y[k]))<2.e-8
        draw(data,rows,ROOT/'review/thermometry')
        return
    OUT.mkdir(parents=True,exist_ok=True)
    for rep in 'ab':
        data=extract(rep)
        positions=evaluate(data)
        write(OUT/('surfaces_'+rep+'.json'),data)
        table(OUT/('windows_'+rep+'.csv'),positions)
        draw(data,positions,FIG if rep=='a' else ROOT/'review/thermo_b')
    for name in ['surfaces_%.json','windows_%.csv']:
        assert sha(OUT/name.replace('%','a'))==sha(OUT/name.replace('%','b')),name
    assert sha(FIG/'apertures.png')==sha(ROOT/'review/thermo_b/apertures.png')
    print('Peak',data['reference_peak_K'])
    for r in positions: print(r['face'],r['plane_mm'],*[round(r[k],5) for k in ['face_max_K','T12_K','T24_K','T40_K','gap40_K','u40_mm','v40_mm']])

if __name__=='__main__':main()
