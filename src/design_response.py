"""Changes within the original cell material, using cell-local coordinates.

All positions are boundaries of actual finite volumes. The display separates
the cells and removes the negative-y half. Each displayed polygon is assigned
one unsmoothed difference. The table integrates all volumes of each cell.
"""
import argparse
import csv
import gzip
import json
import math
from pathlib import Path
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
from plates import new, save, ROOT, FIG, INK, cm
from audit import sha

OBJECTIVES=[('tailored','Peak'),('balanced','Range'),('joint','Joint')]
OUT=ROOT/'results/design_response'


def read(p):
    return json.loads(p.read_text(encoding='utf8'))


def targets(level,trial):
    if trial:
        return [[('fin_coarse_'+a,'fin_coarse_'+b,label)
                 for a,b,label in [('near','even','Offset to alternating'),
                                   ('bank','even','Clustered to alternating'),('bank','near','Clustered to offset')]]]
    groups=[]
    for mm,ref in [(1,'even'),(4,'thick4')]:
        tag='fin_'+level+'_'
        groups.append([(tag+ref,tag+case+str(mm),title+', '+str(6*mm)+' mm')
                      for case,title in OBJECTIVES])
    return groups


def take(record,source,method):
    x=np.array(record['edges'])
    z=np.array(record['z'])
    ny,nx,nz=record['layers'],len(x)-1,len(z)-1
    y=np.linspace(-74.,74.,ny+1)
    i=record['offset']
    T=source[i:i+nx*ny*nz].reshape(ny,nx,nz)
    assert np.array_equal(T[ny//2-1].ravel(),record['T'])
    identities=np.asarray(record['owner'])
    if method=='a':
        cells=np.stack([T[:,identities==k,:] for k in range(1,13)])
    else:
        jj=np.flatnonzero(identities)
        assert np.array_equal(identities[jj],np.repeat(np.arange(1,13),len(jj)//12))
        cells=T[:,jj,:].transpose(1,0,2).reshape(12,-1,ny,nz).transpose(0,2,1,3)
    xe=np.linspace(0,28.,cells.shape[2]+1)
    for k in range(12):
        where=np.flatnonzero(identities==k+1)
        local=x[where[0]:where[-1]+2]-x[where[0]]
        assert np.max(np.abs(local-xe))<1.e-7
        assert record['level'] and len(where)==len(xe)-1
    assert y[ny//2]==0. and abs(z[-1]-115.)<1.e-8
    assert abs(np.ptp(record['means'])-record['spread'])<1.e-7
    assert abs(cells.max()-record['peak'])<1.e-8
    return cells,xe,y,z


def compare(a,b,source,method):
    assert a['level']==b['level'] and a['mass']==b['mass']
    if 'bank' not in a['study'] and 'near' not in a['study']:
        assert a['gaps']==b['gaps']==[1,3,5,7,9,11]
    base,x,y,z=take(a,source,method)
    item,xx,yy,zz=take(b,source,method)
    for low,high in [(x,xx),(y,yy),(z,zz)]:assert np.array_equal(low,high)
    field=item-base
    if method=='a':
        volumes=np.diff(y)[:,None,None]*np.diff(x)[None,:,None]*np.diff(z)[None,None,:]
        means=(field*volumes[None]).sum((1,2,3))/volumes.sum()
    else:
        means=np.average(field.mean(axis=(1,2)),weights=np.diff(z),axis=1)
    expected=np.array(b['means'])-np.array(a['means'])
    assert np.max(abs(means-expected))<1.e-6
    peak_shifts=item.max(axis=(1,2,3))-base.max(axis=(1,2,3))
    assert abs(float(means.mean())-(b['mean']-a['mean']))<1.e-6
    rows=[]
    for k,r in enumerate(means):
        rows.append(dict(reference=a['study'],design=b['study'],cell=k+1,
                         mean_change_K=float(expected[k]),peak_change_K=float(peak_shifts[k]),
                         lowest_local_change_K=float(field[k].min()),highest_local_change_K=float(field[k].max())))
    return dict(field=field,x=x,y=y,z=z,rows=rows,mean=means)


def data(level,trial,released,method):
    registry=read(ROOT/'viewer/variants.json')
    ids={r['study']:r for r in registry}
    if released:
        raw=gzip.decompress((ROOT/'docs/fields/stacks.pack').read_bytes())
        source=np.frombuffer(raw,dtype='<f8')
    else:
        folder=ROOT/'work/atlas'
        header=read(folder/'stacks.json')
        assert sha(ROOT/'viewer/variants.json')==header['index']
        path=folder/f'stacks_{method}.bin'
        assert sha(path)==header['sha256']
        source=np.fromfile(path,dtype='<f8')
    cols=[]
    for group in targets(level,trial):
        col=[]
        for a,b,label in group:
            item=compare(ids[a],ids[b],source,method)
            item['title']=label
            col.append(item)
        cols.append(col)
    return cols

def surface(ax,item,limit,labels=False):
    field,x,y,z=(item[k] for k in ['field','x','y','z'])
    alpha,beta=np.deg2rad([12,18])
    ca,sa,cb,sb=np.cos(alpha),np.sin(alpha),np.cos(beta),np.sin(beta)
    def project(xp,yp,zp):
        return np.stack([ca*xp+sa*yp,-sa*sb*xp+ca*sb*yp+cb*zp],axis=-1)
    polygons,values,frames=[],[],[]
    def plane(X,Y,Z,T):
        xy=project(X,Y,Z)
        quad=np.stack([xy[:-1,:-1],xy[:-1,1:],xy[1:,1:],xy[1:,:-1]],axis=-2)
        assert xy.shape[:2]==tuple(a+1 for a in T.shape)
        polygons.append(quad.reshape(-1,4,2));values.append(T.ravel())
        frames.append(xy[[0,0,-1,-1,0],[0,-1,-1,0,0]])
    mid=(len(y)-1)//2
    previous=-math.inf
    for i in range(12):
        edge=x+i*47.
        assert ca*edge[0]>previous
        previous=ca*edge[-1]+sa*74.
        if labels:
            centre=project((edge[0]+edge[-1])/2,37.,0.)[0]
            ax.text(centre,-.024,str(i+1),transform=ax.get_xaxis_transform(),
                    ha='center',va='top',size=7.1,color=INK,clip_on=False)
        zf,xf=np.meshgrid(z,edge)
        zc,yc=np.meshgrid(z,y[mid:])
        xt,yt=np.meshgrid(edge,y[mid:])
        plane(xf,0,zf,field[i,mid,:,:])
        plane(edge[-1],yc,zc,field[i,mid:,-1,:])
        plane(xt,yt,115.,field[i,mid:,:,-1])
    xy,T=np.concatenate(polygons),np.concatenate(values)
    assert abs(T).max()<=limit
    assert len(xy)==len(T)
    poly=PolyCollection(xy,array=T,cmap=cm.vik,clim=(-limit,limit),
                        ec='face',lw=.13,antialiased=False,rasterized=True)
    ax.add_collection(poly)
    for f in frames:ax.plot(f[:,0],f[:,1],color=INK,lw=.27,alpha=.82)
    ax.set(xlim=(xy[:,:,0].min()-1.,xy[:,:,0].max()+1.),
           ylim=(xy[:,:,1].min()-1.,xy[:,:,1].max()+1.),aspect='equal')
    ax.axis('off')
    return dict(title=item['title'],faces=len(T),lo=float(T.min()),hi=float(T.max()),limit=limit)


def make(cols,tag,out):
    fig=new(81*len(cols),113)
    n=len(cols)
    info=[]
    for j,group in enumerate(cols):
        maximum=max(np.max(abs(case['field'])) for case in group)
        step=.1 if maximum<1.6 else 1.
        limit=round(step*math.ceil(maximum/step),4)
        for i,case in enumerate(group):
            ax=fig.add_axes([(j+.018)/n,(80-33*i)/113,.965/n,26/113])
            note=surface(ax,case,limit,i==len(group)-1)
            info.append(note)
            fig.text((j+.023)/n,(108-33*i)/113,
                     r'$\mathbf{'+chr(97+i*n+j)+r'}$   '+case['title'],
                     ha='left',va='bottom',size=8.6,color=INK)
        bar=fig.add_axes([(j+.194)/n,6.45/113,.76/n,2.8/113])
        norm=Normalize(-limit,limit)
        cb=fig.colorbar(ScalarMappable(cmap=cm.vik,norm=norm),cax=bar,
                       orientation='horizontal',ticks=np.linspace(-limit,limit,5))
        cb.outline.set_visible(False)
        bar.tick_params(labelsize=7.4,length=1.8,pad=1.35)
        fig.text((j+.153)/n,7.8/113,r'$\Delta T$ (K)',ha='right',va='center',size=8.)
    fig.canvas.draw()
    b=fig.get_tightbbox(fig.canvas.get_renderer())
    assert b.x0>0 and b.y0>0 and b.x1<fig.get_figwidth() and b.y1<fig.get_figheight(),b
    save(fig,tag,out)
    return info


def run(level,trial,released):
    target='trial' if trial else level
    name='response_'+target
    dest=ROOT/'review/response'
    if level in ('medium','fine') and not trial and not released:dest=FIG
    alternate=ROOT/'review/response_b'
    first=data(level,trial,released,'a')
    second=data(level,trial,released,'b')
    rows=[]
    for group,b in zip(first,second):
        for v,r in zip(group,b):
            assert np.array_equal(v['field'],r['field'])
            assert np.max(abs(v['mean']-r['mean']))<1.e-10
            assert v['rows']==r['rows']
            rows.extend(v['rows'])
    scale=make(first,name,dest)
    assert scale==make(second,name,alternate)
    assert sha(dest/(name+'.png'))==sha(alternate/(name+'.png'))
    folder=ROOT/'review/response' if trial or released else OUT
    folder.mkdir(exist_ok=True,parents=True)
    p=folder/(name+'.csv')
    with p.open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)
    meta=dict(level=level,faces=scale,source=sha(p),bitmap=sha(dest/(name+'.png')))
    record=folder/(name+'.json')
    record.write_text(json.dumps(meta,indent=2),encoding='utf8')
    if released:
        assert sha(ROOT/'data/design'/p.name)==sha(p)
        assert meta==read(ROOT/'data/design'/record.name)
        assert sha(ROOT/'figures'/(name+'.png'))==meta['bitmap']
    print(level,len(rows),'cell comparisons',sum(t['faces'] for t in scale),'visible faces',meta['bitmap'])


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--grid',default='medium',choices=['coarse','medium','fine'])
    cli.add_argument('--trial',action='store_true')
    cli.add_argument('--released',action='store_true')
    opts=cli.parse_args()
    assert not (opts.released and opts.trial)
    run(opts.grid,opts.trial,opts.released)
