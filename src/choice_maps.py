"""Within-design variation, using one number per original cell in each configuration."""
import argparse,csv,gzip,json,math
from pathlib import Path
from hashlib import sha256
import numpy as np
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from plates import ROOT,FIG,cm,new,INK,panel,save
from audit import readj,write,table,sha

GROUPS=[
 ('original','Original'),('even','6 × 1 mm'),('thick4','6 × 4 mm'),
 ('eight','8 × 3 mm'),('tailored1','6 mm, peak'),('balanced1','6 mm, range'),('joint1','6 mm, joint'),
 ('tailored4','24 mm, peak'),('balanced4','24 mm, range'),('joint4','24 mm, joint')
]

def load_series(level,released):
    registry=readj(ROOT/'viewer/variants.json')
    lookup={r['study']:r for r in registry}
    def study(key):
        return 'sst_'+level if key=='original' else f'fin_{level}_{key}'
    selected=[(lookup[study(k)],label) for k,label in GROUPS if study(k) in lookup]
    assert len(selected)>=4
    if not released:
        path=ROOT/'work/atlas'
        meta=readj(path/'stacks.json')
        assert sha(ROOT/'viewer/variants.json')==meta['index']
        assert sha(path/'stacks_a.bin')==sha(path/'stacks_b.bin')==meta['sha256']
        data=np.fromfile(path/'stacks_b.bin',dtype='<f8')
    else:
        data=np.frombuffer(gzip.decompress((ROOT/'docs/fields/stacks.pack').read_bytes()),dtype='<f8')
    output=[]
    for r,label in selected:
        stem=r['study']
        if released:
            csvpath=ROOT/'data/design/cells'/(stem+'.csv')
        else:
            csvpath=ROOT/'results'/(stem+'_a')/'cell_summary.csv'
            assert sha(csvpath)==sha(ROOT/'results'/(stem+'_b')/'cell_summary.csv')
        with csvpath.open(encoding='utf-8-sig') as fp:rows=list(csv.DictReader(fp))
        assert len(rows)==12 and [int(it['cell']) for it in rows]==list(range(1,13))
        nx,ny,nz=len(r['owner']),r['layers'],len(r['z'])-1
        start=r['offset']
        C=data[start:start+nx*ny*nz].reshape(ny,nx,nz)
        dx=np.diff(r['edges']);dz=np.diff(r['z'])
        assert np.isclose(dz.sum(),115)
        expected=np.array([[float(row[c]) for row in rows] for c in ['T_mean','T_max']])
        measured=np.zeros((2,12))
        span=[]
        for j in range(12):
            here=np.asarray(r['owner'])==j+1
            assert abs(dx[here].sum()-28.)<1.e-8
            vol=np.broadcast_to(dx[here][None,:,None]*dz[None,None,:]*148./ny,C[:,here,:].shape)
            assert abs(vol.sum()-(28*148*115))<1.e-6
            T=C[:,here,:]
            measured[:,j]=np.average(T,weights=vol),T.max()
            span.append(float(T.max()-T.min()))
            assert abs(span[-1]-float(rows[j]['span']))<1.e-8
        err=float(abs(measured-expected).max())
        assert err<1.e-6 and abs(expected[1].max()-r['peak'])<1.e-9
        assert abs(np.ptp(expected[0])-r['spread'])<1.e-9
        assert abs(expected[0].mean()-r['mean'])<1.e-6
        assert np.max(abs(np.array(r['means'])-expected[0]))<1.e-7
        # Subtract each design's own row mean. The solid volumes of all cells are equal.
        field=expected-expected.mean(1,keepdims=True)
        other=measured-np.array([math.fsum(A)/12 for A in measured])[:,None]
        assert abs(field-other).max()<1.e-6
        assert np.max(abs(field.sum(1)))<1.e-10
        output.append(dict(study=stem,label=label,error=err,raw=expected,
          table=field,recomputed=other,peak=float(expected[1].max()),spread=float(np.ptp(expected[0])),
          peak_range=float(np.ptp(expected[1])),within_max=max(span),mass=r['mass']))
    return output


def plot(items,key,dest):
    n=len(items)
    rowheight=min(6.1,max(3.9,40./n))
    height=34+2*(n*rowheight+6.3)
    width=162.
    fig=new(width,height)
    values=np.stack([r[key] for r in items],axis=1)
    lim=math.ceil(np.max(abs(values))*10)/10
    norm=Normalize(-lim,lim)
    cmap=cm.vik
    axes=[]
    for j in range(2):
        left,bot=26.5,21.8+(1-j)*(n*rowheight+12.6)
        ax=fig.add_axes([left/width,bot/height,134/width,n*rowheight/height])
        axes.append(ax)
        # Label precision agrees with the bins shown in print.
        data=values[j].round(2)
        ax.imshow(data,origin='upper',aspect='auto',norm=norm,cmap=cmap,interpolation='none')
        ax.set_xticks(range(12),[str(i) for i in range(1,13)])
        ax.set_yticks(range(n),[r['label'] for r in items])
        ax.tick_params(length=0,labelsize=8.2,pad=3,bottom=False,labelbottom=j==1)
        ax.spines[:].set_visible(False)
        for t in np.arange(n-1)+.5:ax.axhline(t,c='white',lw=.66)
        for t in np.arange(11)+.5:ax.axvline(t,c='white',lw=.65)
        for iy,row in enumerate(data):
            for ix,q in enumerate(row):
                txt='0.00' if abs(q)<.005 else f'{q:.2f}'.replace('-','−')
                rgb=np.array(cmap(norm(q))[:3])
                rgb=np.where(rgb>.04045,((rgb+.055)/1.055)**2.4,rgb/12.92)
                lum=rgb@[.2126,.7152,.0722]
                ax.text(ix,iy,txt,ha='center',va='center',size=7.5,c=INK if lum>.21 else 'white')
        fig.text(left/width,(bot+n*rowheight+2.1)/height,
                 (r'$\mathbf{a}$   Cell mean relative to the stack mean' if j==0 else
                  r'$\mathbf{b}$   Cell peak relative to the mean of the twelve peaks'),
                 va='bottom',ha='left',size=9.1)
    fig.text(.132,19.4/height,'Cell',ha='right',va='center',size=8.2)
    cax=fig.add_axes([.446,6.65/height,.443,2.85/height])
    bar=fig.colorbar(ScalarMappable(norm=norm,cmap=cmap),cax=cax,orientation='horizontal',ticks=np.linspace(-lim,lim,5))
    bar.outline.set_visible(False)
    bar.ax.tick_params(length=2,labelsize=8,pad=1.4)
    fig.text(.419,8.07/height,'Temperature difference (K)',va='center',ha='right',size=8.7)
    fig.canvas.draw()
    rend=fig.canvas.get_renderer()
    bb=fig.get_tightbbox(rend)
    assert bb.x0>0 and bb.y0>0 and bb.x1<fig.get_figwidth() and bb.y1<fig.get_figheight(),bb
    assert axes[1].get_tightbbox(rend).y0>cax.get_tightbbox(rend).y1+3
    save(fig,'choice_maps',dest)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--released',action='store_true')
    parser.add_argument('--preview',action='store_true')
    opts=parser.parse_args()
    level='coarse' if opts.preview else 'fine'
    items=load_series(level,opts.released)
    dest=ROOT/'review/choices' if opts.released or opts.preview else FIG
    alternate=ROOT/'review/choices_alt'
    out=ROOT/'review/choices' if opts.released or opts.preview else ROOT/'results/choices'
    out.mkdir(exist_ok=True,parents=True)
    plot(items,'table',dest)
    plot(items,'recomputed',alternate)
    assert sha(dest/'choice_maps.png')==sha(alternate/'choice_maps.png')
    rows=[]
    for a in items:
        print(a['study'],a['error'],a['peak'],a['spread'],a['peak_range'],a['within_max'])
        for j in range(12):
            rows.append(dict(study=a['study'],cell=j+1,mean_K=a['raw'][0,j],peak_K=a['raw'][1,j],
                       mean_offset_K=a['table'][0,j],peak_offset_K=a['table'][1,j]))
    table(out/'cell_offsets.csv',rows)
    records=[{k:v for k,v in r.items() if k not in ('raw','table','recomputed')} for r in items]
    write(out/'summary.json',dict(cases=records,source=sha(out/'cell_offsets.csv'),figure=sha(dest/'choice_maps.png')))
    if opts.released and not opts.preview:
        assert sha(out/'cell_offsets.csv')==sha(ROOT/'data/design/cell_offsets.csv')
        assert sha(dest/'choice_maps.png')==sha(ROOT/'figures/choice_maps.png')
if __name__=='__main__':main()
