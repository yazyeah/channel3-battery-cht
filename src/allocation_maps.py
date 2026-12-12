"""Thermal performance of the fixed-mass allocations.

Uncoupled data use the prescribed temperature trace and the 48-layer screen.
Coupled sections are the control volumes adjacent to y = 0 on the outlet side.
"""
from pathlib import Path
import argparse
import math
import csv
import gzip
import numpy as np
import matplotlib as mpl
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, FormatStrFormatter
from plates import FIG, INK, ROOT, cm, new, panel, save
from audit import readj,write,sha

RED='#B24323'
SEA='#006F71'
BLUE='#205C83'
DOT='#23546E'
labels=['Equal thickness','Minimum peak','Minimum spread','Other trade-off points']
styles=[('D',INK,24),('o',RED,27),('s',BLUE,24),('o',SEA,10)]
gaps=(1,3,5,7,9,11)


def chart(mm,reference='tables'):
    p=ROOT/'results'/'screen'/f'tailored{mm}'
    pub=ROOT/'data'/'design'
    if reference=='client':
        meta=readj(p/'chart.json')
        raw=np.fromfile(p/'chart.bin',dtype='<f8').reshape(-1,6)
        cloud=raw[:,1:3]
        front=np.array(meta['active'])
        uniform=meta['targets']['uniform']
        assert sha(p/'chart.bin')==readj(p/'client.json')['data']
        assert meta['targets']['min_peak']==0 and meta['targets']['min_spread']==int(front[-1])
    else:
        source=pub/f'tailored{mm}_48.csv.gz' if reference=='public' else p/'candidates_48.csv.gz'
        with gzip.open(source,'rt',encoding='ascii') as f:
            raw=np.loadtxt(f,delimiter=',',skiprows=1)
        assert raw.shape==(32661,12) and abs(raw[:,:6].sum(1)-6*mm).max()<1e-9
        cloud=raw[:,6:8]
        front=np.flatnonzero(raw[:,11]==1.)
        u=np.flatnonzero((raw[:,:6]==mm).all(1))
        assert len(u)==1
        uniform=int(u[0])
    assert len(cloud)==32661 and len(front)>=2
    assert np.array_equal(front,np.r_[0,1+np.flatnonzero(np.diff(np.minimum.accumulate(cloud[:,1]))<0)])
    assert cloud[:,1].argmin()==front[-1] and cloud[:,0].min()>=cloud[0,0]-1e-7
    return cloud,front,uniform


def tradeoffs(masses,folder,reference='tables'):
    width=len(masses)
    fig=new(83*width,114)
    for j,mm in enumerate(masses):
        cloud,front,uniform=chart(mm,reference)
        origin=cloud[front[0],0]
        i0,i1=int(front[0]),int(front[-1])
        for row in (0,1):
            ax=fig.add_axes([(.148+j)/width,.623-.47*row,.804/width,.295])
            y=cloud[:,1]
            if row:
                x=1000.*(cloud[:,0]-origin)
                right=max(1.,x[i1])*1.21
                high=y[i0]*1.18
                extent=(-.048*right,right,0.,high)
                xlabel='Peak above the minimum (mK)'
                title='Trade-off region, '+str(6*mm)+' mm'
                ax.xaxis.set_major_locator(MaxNLocator(nbins=5,steps=[1,2,2.5,5,10],min_n_ticks=3))
                ax.yaxis.set_major_locator(MaxNLocator(nbins=4,min_n_ticks=3))
            else:
                x=cloud[:,0]
                high=y.max()*1.04
                extent=(x.min()-.048*np.ptp(x),x.max()+.03*np.ptp(x),0.,high)
                xlabel='Peak temperature (K)'
                title='All allocations, '+str(6*mm)+' mm total'
                ax.xaxis.set_major_locator(MaxNLocator(nbins=4,min_n_ticks=3))
                ax.xaxis.set_major_formatter(FormatStrFormatter('%.1f' if np.ptp(x)>.48 else '%.2f'))
                ax.yaxis.set_major_locator(MaxNLocator(nbins=4,min_n_ticks=3))
            ax.set(xlim=extent[:2],ylim=extent[2:],xlabel=xlabel,ylabel='Range of means (K)')
            ax.grid(which='major',color='#DBE2E6',lw=.35,zorder=0)
            ax.set_axisbelow(True)
            vis=(x>=extent[0])&(x<=extent[1])&(y<=extent[3])
            if not row:assert vis.all()
            assert vis[front].all()
            ax.scatter(x[vis],y[vis],s=3.1 if row else .82,lw=0,c=DOT,alpha=.56 if row else .14,rasterized=True)
            for idx,case in [(3,front[1:-1]),(0,np.array([uniform])),(1,np.array([i0])),(2,np.array([i1]))]:
                shape,colour,size=styles[idx]
                if not vis[case].any():continue
                ax.scatter(x[case],y[case],s=size if row else size*.86,marker=shape,
                           c=colour,edgecolors='white',lw=.55,zorder=4)
            panel(ax,'abcd'[row*width+j],title,x=-.11,y=1.058)
    handles=[Line2D([],[],linestyle='none',marker=s,ms=math.sqrt(n),mec=c,mew=.3,
                    mfc=c,label=t) for (s,c,n),t in zip(styles,labels)]
    fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.512,-.002),ncol=4 if width==2 else 2,
               handletextpad=.08,columnspacing=1.4,fontsize=8.25)
    save(fig,'allocations',folder)


def cases(reference):
    names={}
    names_file=ROOT/'data/design/solutions.csv' if reference=='public' else ROOT/'results/verification/atlas_sections.csv'
    with names_file.open(encoding='utf-8') as f:
        index=[r['study' if reference=='public' else 'stem'] for r in csv.DictReader(f)]
    for name,record in zip(index,readj(ROOT/'viewer/variants.json'),strict=True):
        if reference=='check':
            from variant_fields import extract
            assert record==dict(label=record['label'],study=name,layers=record['layers'],offset=record['offset'],
                                **extract(name+'_b'))
            record=extract(name+'_b')
        names[name]=record
    return names


def changes(mm,source):
    common='fin_coarse_'
    ref=source[common+('even' if mm==1 else 'thick4')]
    design=[source[common+theme+str(mm)] for theme in ('tailored','balanced')]
    def section(r):
        assert abs(r['mass']-ref['mass'])<1.e-12 and tuple(r['gaps'])==gaps
        assert r['n']==ref['n'] and r['owner']==ref['owner']
        assert r['z']==ref['z'] and r['y']==ref['y']
        x=np.asarray(r['edges'])
        z=np.asarray(r['z'])
        t=np.asarray(r['T']).reshape(len(x)-1,len(z)-1).T
        assert abs(t.max()-r['peak'])<.03
        return x,z,t
    x0,z,t0=section(ref)
    records=[]
    for case in design:
        x,zz,t=section(case)
        # Match by ordinal column and layer in each individual cell or sheet.
        for col in range(1,13):
            sel=np.asarray(ref['owner'])==col
            assert abs(np.diff(x)[sel]-np.diff(x0)[sel]).max()<1e-8
            assert np.ptp(x[:-1][sel]-x0[:-1][sel])<1e-8
        records.append((x,zz,t-t0))
    return records


def heat_change(masses,folder,reference='tables'):
    source=cases(reference)
    fig=new(166,55*len(masses)+4)
    summary=[]
    for row,mm in enumerate(masses):
        data=changes(mm,source)
        largest=max(abs(line[2]).max() for line in data)
        amount=math.ceil(largest*20)/20.
        assert 0<largest<=amount
        norm=mpl.colors.Normalize(-amount,amount)
        for col,(x,z,delta) in enumerate(data):
            a=fig.add_axes([.068+.47*col,(len(masses)-row-.696)/len(masses),.413,.481/len(masses)])
            a.pcolormesh(x,z,delta,cmap=cm.vik,norm=norm,shading='flat',rasterized=True)
            a.set(xticks=[0,90,180,270,360],yticks=[0,55,115],
                  xlim=(0,366),ylim=(0,115),ylabel='$z$ (mm)',xlabel='$x$ (mm)')
            panel(a,'abcd'[row*2+col],('Peak target' if not col else 'Uniformity target')+
                  ', '+str(6*mm)+' mm total',x=-.065,y=1.055)
            summary.append(dict(nominal_mm=mm,objective=['peak','spread'][col],lower=-amount,
                upper=amount,minimum_K=float(delta.min()),maximum_K=float(delta.max()),shape=delta.shape))
        axis=fig.add_axes([.286,(len(masses)-row-.932)/len(masses),.524,.042/len(masses)])
        bar=fig.colorbar(mpl.cm.ScalarMappable(norm=norm,cmap=cm.vik),cax=axis,orientation='horizontal',
                         ticks=np.linspace(-amount,amount,5))
        bar.outline.set_visible(False)
        bar.ax.tick_params(labelsize=7.8,length=2,pad=1.65)
        axis.text(-.055,.5,r'$\Delta T$ (K)',transform=axis.transAxes,va='center',ha='right')
    save(fig,'coupled_changes',folder)
    return summary


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--source',default='tables',choices=('tables','client','public','check'))
    cli.add_argument('--masses',type=int,nargs='+',choices=[1,4],default=[1,4])
    cli.add_argument('--output',type=Path)
    cli.add_argument('--coupled',action='store_true')
    args=cli.parse_args()
    out=args.output or FIG
    if args.masses!=[1,4] and out==FIG:raise ValueError('Use a draft directory for partial results')
    tradeoffs(args.masses,out,args.source)
    if args.coupled:
        details=heat_change(args.masses,out,args.source)
        dest=ROOT/'results/verification'
        dest.mkdir(parents=True,exist_ok=True)
        write(dest/('gauge_changes_'+args.source+'.json'),details)
        print(details)
