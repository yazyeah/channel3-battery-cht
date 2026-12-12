"""Place untouched Ansys frames next to type-set colour keys read from matching native legends.

Both source copies are produced by Fluent itself with the legend on and off. The data image is
not recoloured. Coordinates, swatch columns and colour limits are retained for traceability.
"""
import sys, json, re, math, os, argparse
import numpy as np
from PIL import Image
from pathlib import Path
from plates import new,plt,MM,INK
from audit import ROOT,write,readj,table,sha

def rgb(p):
    with Image.open(p) as image:return np.asarray(image.convert('RGB'))

def swatch(raw,model):
    assert raw.shape==model.shape
    h,w=raw.shape[:2]
    n=w//12
    diff=np.abs(raw[:,:n].astype(int)-model[:,:n].astype(int)).max(axis=2)>3
    centers=np.flatnonzero(diff.sum(axis=0)>h*.28)
    chunks=[z for z in np.split(centers,np.where(np.diff(centers)>1)[0]+1) if len(z)]
    if not chunks:raise ValueError('No calibrated colour key')
    col=max(chunks,key=len)
    mid=int(np.median(col))
    valid=np.flatnonzero(diff[:,mid])
    runs=[z for z in np.split(valid,np.where(np.diff(valid)>1)[0]+1) if len(z)]
    best=max(runs,key=len)
    a,b=best[0],best[-1]
    assert len(col)>=5 and .29*h < (b-a) < .49*h,(h,w,mid,len(col),a,b)
    # Exclude the antialiased black frame and use the median inside the colour bar.
    pad=max(1,int(np.ceil(w/1050.)))
    area=raw[a+pad:b-pad+1,mid-2:mid+3,:]
    strip=np.median(area,axis=1).astype(np.uint8)
    assert len(np.unique(strip,axis=0))>=10
    return strip,dict(x=mid,y_top=int(a+pad),y_bottom=int(b-pad),band_width=int(len(col)),colours=len(np.unique(strip,axis=0)))

def tick_spec(field,lim,room):
    lo,hi=lim
    unit={'pressure':'Pa','velocity-magnitude':'m s$^{-1}$','wall-shear':'Pa','y-plus':'$y^+$',
          'temperature':'K','wall-temperature':'K','heat-flux':'kW m$^{-2}$',
          'vorticity-mag':'s$^{-1}$','viscosity-ratio':'$\\mu_t/\\mu$'}[field]
    factor=.001 if field=='heat-flux' else 1.
    lo*=factor;hi*=factor
    ranges={(0.,.26):([0.,.065,.13,.195,.26],3),(-12.,116.):([-12,20,52,84,116],0),
            (293.15,296.30):([293.15,294.,295.,296.30],2),
            (294.2,296.3):([294.2,294.9,295.6,296.3],1),
            (290.,390.):([290,315,340,365,390],0),
            (290.,330.):([290,300,310,320,330],0),
            (0.,.5):([0.,.1,.2,.3,.4,.5],1),
            (-.5,13.):([-.5,4.,8.5,13.],1),(0.,2.1):([0.,.7,1.4,2.1],1)}
    k=(round(lo,5),round(hi,5))
    if k in ranges:ticks,d=ranges[k]
    else:
        ticks=np.linspace(lo,hi,5)
        if hi-lo>20:d=1
        else:d=2
    if room/(len(ticks)-1)<3.15:
        if room>9:ticks=np.linspace(lo,hi,4)
        else:ticks=np.linspace(lo,hi,3)
        d=max(d,1)
    largest=max(abs(q) for q in ticks)
    def format_number(v):
        if abs(v)<1e-9:return '0'
        return f'{v:.{d}f}'.rstrip('0').rstrip('.').replace('-','−') if d else f'{v:.0f}'.replace('-','−')
    labels=[format_number(v) for v in ticks]
    # Ticks are located at the exact numbers that are printed, including any decimal rounding.
    ticks=np.array([float(v.replace('−','-')) for v in labels])
    assert np.all(np.diff(ticks)>0)
    if not np.allclose(ticks[[0,-1]],[lo,hi],atol=1e-7):
        ticks[[0,-1]]=[lo,hi]
        labels[0]=f'{lo:g}'.replace('-','−')
        labels[-1]=f'{hi:g}'.replace('-','−')
    return (lo,hi),ticks,labels,unit

def frame(folder,name,meta,out,wmm=78.24,prefix='',preview=False):
    legend=meta['legend']
    f=folder/(name+'.png')
    assert sha(f)==meta['sha256'] and f.is_file()
    orig=rgb(f)
    data=orig
    summary=dict(name=name,native_bytes=f.stat().st_size,native_sha=meta['sha256'],has_legend=legend)
    if legend:
        clean=folder/'field'/(name+'.png')
        assert sha(clean)==meta['field_only']['sha256']
        data=rgb(clean)
        field=meta['object']['field']
        bounds=meta['object']['range_options']
        settings=meta['object']['color_map']
        assert not bounds['auto_range'] and not settings['log_scale']
        lim=[bounds['minimum'],bounds['maximum']]
        strip,ref=swatch(orig,data)
        summary.update(**ref,field=field,low=lim[0],high=lim[1],palette=settings['color'],field_sha=sha(clean))
    h,w=data.shape[:2]
    assert [w,h]==meta['actual_pixels']
    # Reserve space outside the model and watermark for type-set legible labels.
    if legend:
        where=np.nonzero(np.min(data[:,:w//2],axis=2)<244)
        start=where[1].min()/w if len(where[1]) else .5
        reserve=12.75 if wmm>=72 else 10.6
        margin=max(0.,(reserve-wmm*start)/(1.-start))
    else:margin=0.
    height=(wmm-margin)*h/w
    fig=new(wmm,height)
    ax=fig.add_axes([margin/wmm,0.,1.-margin/wmm,1.])
    ax.imshow(data,interpolation='none',aspect='auto',resample=False)
    ax.axis('off')
    if legend:
        bh=min(height*.594,28.5)
        if height<24:bh=height*.49
        y0=(height-bh)*.49-1.
        x0=1.62 if wmm>=72 else .9
        bw=1.78 if wmm>=72 else 1.3
        span,ticks,labels,u=tick_spec(field,lim,bh)
        bar=fig.add_axes([x0/wmm,y0/height,bw/wmm,bh/height])
        bar.imshow(strip[:,None,:],extent=(0,1,span[0],span[1]),origin='upper',aspect='auto',
                   interpolation='none',resample=False)
        bar.set(xlim=(0,1),ylim=span,xticks=[],yticks=ticks,yticklabels=labels)
        bar.yaxis.tick_right()
        size=7.3 if wmm>=72 else 6.6
        bar.tick_params(axis='y',labelsize=size,width=.43,length=1.4,pad=1.2,colors=INK)
        for spine in bar.spines.values():
            spine.set_visible(True);spine.set_linewidth(.35)
        fig.text(.84/wmm,(y0+bh+1.58)/height,u,ha='left',va='bottom',fontsize=size+.15)
        summary.update(label_ticks=ticks.tolist(),unit=u,margin_mm=margin)
    p=out/(prefix+name+'.pdf')
    fig.savefig(p,metadata={'CreationDate':None,'Title':'Ansys Fluent 2025 R2 '+name,'Subject':'Native solve '+folder.name})
    if preview:fig.savefig(out/(prefix+name+'.png'),dpi=250)
    plt.close(fig)
    import pymupdf as mupdf
    with mupdf.open(p) as doc:
        objects=doc[0].get_images()
        main=next(x for x in objects if x[2]==w and x[3]==h)
        pix=mupdf.Pixmap(doc,main[0])
        check=np.frombuffer(pix.samples,dtype=np.uint8).reshape(h,w,pix.n)[:,:,:3]
        # PDF backends may encode scanlines from bottom to top and set a negative y transform.
        tx=doc[0].get_image_rects(main[0],transform=True)[0][1]
        assert tx.a>0 and tx.b==0 and tx.c==0
        if tx.d<0:check=check[::-1]
        assert np.array_equal(check,data),('Native pixels not preserved',name)
        if legend:
            entry=next(x for x in objects if x[2]==1 and x[3]==len(strip))
            colour=mupdf.Pixmap(doc,entry[0])
            bar_data=np.frombuffer(colour.samples,dtype=np.uint8).reshape(-1,colour.n)[:,:3]
            if doc[0].get_image_rects(entry[0],transform=True)[0][1].d<0:bar_data=bar_data[::-1]
            assert np.array_equal(bar_data,strip),('Colour key mismatch',name)
        summary['embedded_unchanged']=True
    return summary

def run(source,output,prefix='',names=None,preview=False):
    wd=ROOT/'work'/source
    md=readj(wd/'native_images.json')
    out=Path(output)
    out.mkdir(exist_ok=True,parents=True)
    record=wd/'print_metadata.json'
    manifest=readj(record) if names and record.is_file() else {}
    if names:
        assert set(names)<=md.keys()
        manifest={key:row for key,row in manifest.items() if key in md and row['native_sha']==md[key]['sha256']}
    for k,r in md.items():
        if names and k not in names:continue
        small=prefix.startswith('layout_') or (not prefix and k in ['cell-x29','cell-x185','cell-x337','cell-vertical','cell-y68'])
        small=small or (prefix=='detail-' and k=='cell-flank')
        size=51.52 if small else 78.24
        manifest[k]=frame(wd,k,r,out,size,prefix,preview)
        print(k,'OK',flush=True)
        write(wd/'print_metadata.json',manifest)
    return manifest

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('source')
    p.add_argument('out')
    p.add_argument('--names',default='')
    p.add_argument('--prefix',default='')
    p.add_argument('--preview',action='store_true')
    a=p.parse_args()
    run(a.source,a.out,a.prefix,a.names.split(',') if a.names else [],a.preview)

