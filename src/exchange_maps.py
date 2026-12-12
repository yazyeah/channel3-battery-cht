"""Heat transfer on both vertical faces of each spreader and beneath its foot."""
import json
import sys
from pathlib import Path
import numpy as np
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
from plates import new,save,ROOT,panel,cm,INK,FIG
from audit import sha,readj,write,table

DIR=ROOT/'results/interfaces'
LAYOUTS=[('fin_coarse_bank','Clustered'),('fin_coarse_near','Offset'),('fin_coarse_even','Alternating')]


def panel_data(stem,rep):
    agg=readj(DIR/(stem+'.json'))
    folder=DIR/(stem+'_'+rep)
    field=np.load(folder/'surface.npz')
    gaps=field['positions']
    y,z=field['y'],field['z']
    sides=[]
    feet=[]
    for i in gaps:
        wall=field['contact'+str(i)]
        base=field['foot'+str(i)]
        if rep=='a':
            sides.append(wall.mean(axis=2))
            feet.append(base.mean(axis=0))
        else:
            sides.append(np.average(wall,axis=-1,weights=np.diff(y)))
            feet.append((base[0]+base[1])/2.)
    side=np.stack(sides)
    foot=np.stack(feet)
    # The layout study compares 1 mm sheets on a common grid.
    total=np.sum(side*.148*np.diff(z)[None,None,:]*1.e-3)
    into=np.sum(foot*np.diff(y)[None,:]*1.e-6)
    assert abs(total-agg['total_in_W']+agg['return_W'])<1.e-7
    assert abs(into-agg['foot_W'])<1.e-7
    field.close()
    return gaps,side*.001,foot*.001,y,z


def render(rep):
    fig=new(160,96)
    top=ScalarMappable(norm=Normalize(-2.5,2.5),cmap=cm.vik)
    low=ScalarMappable(norm=Normalize(75.,120.),cmap=cm.batlow)
    sets={}
    summary=[]
    for ix,(stem,name) in enumerate(LAYOUTS):
        gaps,q,f,y,z=panel_data(stem,rep)
        assert top.norm.vmin<q.min() and q.max()<top.norm.vmax
        assert low.norm.vmin<f.min() and f.max()<low.norm.vmax
        summary.append(dict(design=name,vertical_min=q.min(),vertical_max=q.max(),foot_min=f.min(),foot_max=f.max()))
        for k,a in [('side',q),('feet',f),('y',y),('z',z),('gaps',gaps)]:
            sets[stem+'_'+k]=a
        left=.073+.271*ix
        a=fig.add_axes([left,.575,.249,.34])
        b=fig.add_axes([left,.129,.249,.34])
        for j,number in enumerate(gaps):
            a.pcolormesh([j+.06,j+.50,j+.94],z,q[j].T,cmap=top.cmap,norm=top.norm,shading='flat')
            a.plot([j+.5]*2,[0.,115.],color=INK,lw=.33,alpha=.55)
            b.pcolormesh([j+.06,j+.94],y,f[[j]].T,cmap=low.cmap,norm=low.norm,shading='flat')
        for ax,ends,yt,yl in [(a,(0,115),[0,25,50,75,100,115],r'Height $z$ (mm)'),
                              (b,(-74,74),[-74,-40,0,40,74],r'Position $y$ (mm)')]:
            ax.set(xlim=(0,6),ylim=ends,xticks=np.arange(6)+.5,xticklabels=[str(int(v)) for v in gaps],yticks=yt)
            ax.tick_params(axis='x',length=1.9,direction='out',pad=2.)
            if ix:ax.tick_params(labelleft=False,left=False)
            else:ax.set_ylabel(yl,labelpad=1.)
            ax.spines['left'].set_visible(not ix)
            ax.spines['bottom'].set_linewidth(.45)
        b.set_xlabel('Gap after cell',labelpad=1.35)
        panel(a,'abc'[ix],name,y=1.044)
    for pos,sm,ticks,lab in [(.575,top,[-2.5,-1.25,0.,1.25,2.5],'Cell to sheet'),
                              (.129,low,[75,90,105,120],'Sheet to plate')]:
        cb=fig.add_axes([.898,pos,.014,.34])
        scale=fig.colorbar(sm,cax=cb,orientation='vertical',ticks=ticks)
        scale.outline.set_linewidth(.48)
        cb.tick_params(pad=1.7,labelsize=7.7,length=2.)
        cb.text(.55,1.038,lab,transform=cb.transAxes,ha='center',va='bottom',fontsize=8.25)
        cb.text(1.39,-.066,r'kW m$^{-2}$',transform=cb.transAxes,ha='center',va='top',fontsize=8.)
    fig.canvas.draw()
    box=fig.get_tightbbox(fig.canvas.get_renderer())
    assert box.x0>0 and box.y0>0 and box.x1<fig.get_figwidth() and box.y1<fig.get_figheight(),box
    path=FIG if rep=='a' else ROOT/'review/appendix_b'
    save(fig,'sheet_transfer',path)
    np.savez(DIR/('plot_'+rep+'.npz'),**sets)
    table(DIR/('plot_'+rep+'.csv'),summary)
    return sets


if __name__=='__main__':
    a,b=[render(r) for r in 'ab']
    errors={k:float(abs(a[k]-b[k]).max()) for k in a}
    assert max(errors.values())<1.e-11
    parts=[FIG/'sheet_transfer.png',ROOT/'review/appendix_b/sheet_transfer.png']
    assert sha(parts[0])==sha(parts[1])
    write(DIR/'comparison.json',dict(figure=sha(FIG/'sheet_transfer.pdf'),same_pixels=True,difference=errors))
    print('Identical panels with maximum numerical difference',max(errors.values()))
