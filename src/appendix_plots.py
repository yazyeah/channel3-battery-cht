"""Quantitative appendix figures. Values are read from physical results, never digitised from pictures."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import csv,json,math,sys
from pathlib import Path
from itertools import combinations
import numpy as np
import matplotlib as mpl
from plates import ROOT,FIG,cm,new,save,plt,panel,COL,INK,MM
from audit import readj,table,sha
from design import screen
from recheck_screen import graph
from matplotlib.colors import Normalize
from matplotlib.patches import Rectangle
R=ROOT/'results'
S=R/'screen'

def numeric(path):
    return np.genfromtxt(path,names=True,delimiter=',',dtype=None,encoding='utf8')

def point(ax,x,y,tx,ty,label,colour,marker):
    ax.scatter([x],[y],s=18.,ec='white',lw=.45,c=[colour],marker=marker,zorder=6)
    ax.annotate(label,xy=(x,y),xytext=(tx,ty),ha='left',va='center',size=8.2,color=colour,
                arrowprops=dict(arrowstyle='-',color=colour,lw=.52,shrinkA=1,shrinkB=3))

def layout_screen(dest,rep):
    name='independent2.csv' if rep=='b' else 'level2.csv'
    x=numeric(S/name)
    xp=x['peak'].round(7)
    ys=x['spread'].round(7)
    assert len(x)==462 and xp.min()==xp[0]
    choices=['1-3-5-7-9-11','1-3-6-7-8-11','1-2-3-4-5-6']
    idx=[int(np.flatnonzero(x['positions']==c)[0]) for c in choices]
    f=new(160,95)
    a=f.add_axes([.078,.18,.351,.725])
    a.scatter(xp,ys,marker='o',color='#638397',s=6,edgecolor='none',alpha=.68)
    a.set(xlim=(322.7,338.1),ylim=(-.5,16.8),xticks=[324,327,330,333,336],yticks=[0,4,8,12,16],
          xlabel='Peak cell temperature (K)',ylabel='Range of cell means (K)')
    a.tick_params(direction='out')
    panel(a,'a','All 462 arrangements',y=1.036)
    lab=['Alternating','Offset','Clustered']
    coords=[(327.2,.39),(327.3,2.05),(331.4,15.6)]
    col=['#007160','#78417F','#AD4018']
    for j,i in enumerate(idx):
        point(a,xp[i],ys[i],*coords[j],lab[j],col[j],['o','s','D'][j])
    w=.416
    h=.231
    norm=Normalize(295.,340.)
    for j,(place,num,word) in enumerate(zip(choices,idx,lab)):
        v=tuple(map(int,place.split('-')))
        z=screen(v,8,48)
        b,T=graph(v,8,48)
        if rep=='a':T=z['T']
        assert np.isclose(b['peak'],xp[num],rtol=0,atol=1.e-6)
        widths=[]
        for m in range(1,13):
            widths.extend([28./8.]*8)
            if m in v:widths.append(1.)
        edges=np.cumsum(np.r_[0.,widths])
        zz=np.linspace(0.,115.,49)
        assert abs(edges[-1]-342.)<1.e-7
        assert np.allclose((edges[1:]+edges[:-1])*.5,z['X'])
        y0=.699-.293*j
        ax=f.add_axes([.509,y0,w,h])
        mesh=ax.pcolormesh(edges,zz,T.round(7),shading='flat',edgecolor='none',antialiased=False,rasterized=True,cmap=cm.batlow,norm=norm)
        for loc in np.flatnonzero(np.array(widths)==1.):
            ax.add_patch(Rectangle((edges[loc],0.),1.,115.,facecolor='none',edgecolor='white',lw=.42))
        ax.set(xlim=(0,342),ylim=(0,115),xticks=[],yticks=[0,115])
        for s in ax.spines:ax.spines[s].set_visible(True)
        if j==1:ax.set_ylabel('Height (mm)',labelpad=-1)
        if j==2:
            ax.set_xticks([0,85.5,171,256.5,342],labels=['0','85.5','171','256.5','342'])
            ax.set_xlabel('Distance from first cell (mm)')
        ax.tick_params(labelsize=7.6)
        panel(ax,'bcd'[j],word,y=1.014)
        ax.text(1.,1.024,f'{xp[num]:.2f} K',transform=ax.transAxes,ha='right',va='bottom',fontsize=8.4)
    cb=f.add_axes([.939,.179,.013,.705])
    c=f.colorbar(mesh,cax=cb,ticks=[295,305,315,325,335,340])
    c.ax.tick_params(labelsize=7.45,length=1.7,pad=1.4)
    cb.set_title('K',pad=4,fontsize=8.5)
    save(f,'screen_layouts',dest)

def counts(dest,rep):
    data=numeric(S/('counts_high.csv' if rep=='a' else 'sparse_counts_high.csv'))
    assert len(data)==1024
    f=new(160,68)
    for i,(key,label,lim,ticks) in enumerate([('peak','Peak cell temperature (K)',(305.,327.),[305,310,315,320,325]),
                                        ('spread','Range of cell means (K)',(-.42,18.7),[0,4,8,12,16])]):
        assert lim[0]<data[key].min() and data[key].max()<lim[1]
        ax=f.add_axes([.077+i*.496,.195,.417,.687])
        ax.set(xlim=(5.47,11.53),xticks=np.arange(6,12),ylim=lim,yticks=ticks,xlabel='Number of sheets',ylabel=label)
        panel(ax,'ab'[i],['Peak temperature','Uniformity across the twelve cells'][i],y=1.05)
        for n in range(6,12):
            d=data[key][data['n']==n]
            vals=np.sort(d.round(7))
            # Deterministic symmetric density, identical physical y coordinates for reflected designs.
            xx=[];yy=[]
            step=.37
            bin_id=np.floor(vals/step).astype(int)
            for r in np.unique(bin_id):
                v=vals[bin_id==r]
                offsets=np.arange(len(v))
                offsets=((-1.)**offsets)*np.ceil(offsets*.5)
                xx.extend((n+.030*offsets/max(1.,np.abs(offsets).max()/11.)).tolist())
                yy.extend(v.tolist())
            assert np.array_equal(np.sort(yy),vals)
            ax.scatter(xx,yy,s=4.5,marker='o',c='#577C95',alpha=.49,lw=0,zorder=1)
            ax.scatter([n],[vals.min()],marker='D',s=16,c='#C24B26',lw=.4,ec='white',zorder=4)
            if i==0:ax.text(n,326.0,str(len(d)),ha='center',va='center',fontsize=7.6)
        if i==1:
            ax.scatter([9.28],[15.6],s=12,c='#C24B26',marker='D')
            ax.text(9.51,15.6,'Lowest value',va='center',ha='left',fontsize=7.9)
    save(f,'screen_counts',dest)

def residuals(dest,rep):
    f=new(160,64)
    rr=numeric(R/('sst_fine_'+rep)/'residuals.csv')
    i=rr['iteration']
    assert np.array_equal(i,np.arange(1,len(i)+1))
    vel=np.stack([rr[k] for k in ('u','v','w')],axis=1).max(axis=1)
    series=[[(rr['continuity'],'Continuity',COL[0]),(vel,'Largest velocity component',COL[2])],
            [(rr['energy'],'Energy',COL[1]),(rr['k'],'$k$',COL[0]),(rr['omega'],'$\\omega$',COL[2])]]
    for j in range(2):
        a=f.add_axes([.083+.494*j,.181,.411,.699])
        for val,label,c in series[j]:
            a.plot(i,val,color=c,lw=.88,label=label)
        a.set(yscale='log',xlim=(0,400),xticks=np.arange(0,401,100),xlabel='Iteration',ylabel='Scaled residual')
        a.set_ylim([[1.e-14,10.],[1.e-16,1.e5]][j])
        a.set_yticks(10.**np.arange(-12 if j==0 else -16,2 if j==0 else 5,3 if j==0 else 4))
        a.axhline(2.e-7,color='#9CA6AF',dashes=(3,2),lw=.62,zorder=-2)
        if j==1:a.axhline(1.e-8,color='#439591',dashes=(1,2),lw=.62,zorder=-1)
        a.legend(loc='upper right' if j else 'lower left',handletextpad=.5,handlelength=1.65,
                 borderaxespad=.38,fontsize=7.5,labelspacing=.36,ncol=1)
        panel(a,'ab'[j],['Coupled flow','Energy and SST transport'][j],y=1.052)
    save(f,'residuals',dest)

def run():
    from PIL import Image
    log=[]
    other=ROOT/'review'/'appendix_b'
    for fun in [layout_screen,counts,residuals]:
        fun(FIG,'a')
        fun(other,'b')
    for name in ['screen_layouts','screen_counts','residuals']:
        a=FIG/(name+'.png')
        b=other/a.name
        arr=np.asarray(Image.open(a)).astype(np.int16)
        err=np.abs(arr-np.asarray(Image.open(b)))
        log.append(dict(name=name,sha_a=sha(a),sha_b=sha(b),unequal=int((err.max(axis=2)!=0).sum()),max_delta=err.max()))
        print(name,log[-1]['unequal'],log[-1]['max_delta'])
    table(R/'verification'/'appendix_images.csv',log)
    assert max(x['unequal'] for x in log)==0
if __name__=='__main__':run()
