"""Conjugate sensitivity fields, retaining the reference geometry for the flow tests."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import sys, csv
import numpy as np
from pathlib import Path
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
from matplotlib.ticker import FormatStrFormatter
from matplotlib.patches import Circle
from matplotlib.collections import PolyCollection
from plates import Data, new, save, panel, cm, INK, FIG
from audit import ROOT, readj, write, sha, table
from closure import mid_plane
from variant_fields import extract
R=ROOT/'results'
B=ROOT/'review/boundaries_b'
PAIRS=R/'paired'


def ready(stem):
    a=readj(PAIRS/stem/'summary.json')
    assert not a['failed_checks'] and a['tests']==a['exact_groups']
    assert readj(R/(stem+'_a/summary.json'))==readj(R/(stem+'_b/summary.json'))


def note(stem,index=0):
    return readj(R/(stem+'_a/summary.json'))


def before_save(fig,name,dest):
    fig.canvas.draw()
    bb=fig.get_tightbbox(fig.canvas.get_renderer())
    assert bb.x0>=0 and bb.y0>=0 and bb.x1<=fig.get_figwidth() and bb.y1<=fig.get_figheight(),bb
    save(fig,name,dest)


def bar(fig,box,cmap,limits,title,decimals=1,ticks=5):
    ax=fig.add_axes(box)
    sm=ScalarMappable(cmap=cmap,norm=Normalize(*limits))
    cb=fig.colorbar(sm,cax=ax,orientation='horizontal',ticks=np.linspace(*limits,ticks),
                    format=FormatStrFormatter('%.'+str(decimals)+'f'))
    cb.ax.tick_params(labelsize=7.8,pad=1,length=2.)
    cb.set_label(title,labelpad=.2)
    cb.outline.set_linewidth(.4)


def quad(ax,polys,value,limits,cmap):
    assert min(value)>=limits[0] and max(value)<=limits[1]
    item=PolyCollection(polys,array=value,cmap=cmap,clim=limits,lw=.12,ec='face',rasterized=True)
    ax.add_collection(item)
    ax.set_aspect('equal')
    ax.set_axis_off()


def speeds(rep,dest,stems=('low_coarse','sst_coarse','high_coarse')):
    # Normalised speed and absolute temperature in the same control volumes.
    items=[]
    for stem in stems:
        ready(stem)
        d=Data(stem+'_'+rep)
        U=d.cfg.get('velocities',[.128]*3)[0]
        for k in d.cfg.get('velocities',[]):assert k==U
        assert abs(d.stats['flow_lmin']-3*np.pi*.005**2*U*60000)<1.e-6
        K,ids,A=mid_plane(d)
        s,xy,v,q=d.slabs('b')
        i=int(np.argmin(np.linalg.norm(xy-[180.,-39.],axis=1)))
        assert abs(v[i,0]+1)<1e-12 and abs(xy[i,0]-180.)<2. and abs(xy[i,1]+39.)<1.e-8
        c=q[i]
        items.append(dict(name=stem,U=U,plan=d.T[ids],x=float(xy[i,0]),s=float(s[i]),T=d.T[c],ratio=d.speed[c]/U))
        if len(items)==1:
            actual=K
            uv=d.uv.copy()
        else:
            assert np.array_equal(K,actual) and np.array_equal(uv,d.uv)
        assert abs(max(d.T[:d.stats['fluid_n']])-d.stats['t_fl_max'])<1.e-8
        d.close()
    assert all(q['x']==items[0]['x'] and q['s']==items[0]['s'] for q in items)
    temp=(293.1,293.1+max(4,int(np.ceil(max(max(max(q['T']),max(q['plan'])) for q in items)-293.1))))
    speed=(0.,max(2.,np.ceil(max(max(q['ratio']) for q in items)*2)/2))
    fig=new(160,70)
    output=[]
    for j,q in enumerate(items):
        left=.018+.329*j
        ax=fig.add_axes([left,.596,.305,.301])
        quad(ax,actual,q['plan'],temp,cm.lajolla_r)
        ax.set(xlim=(0,366),ylim=(-79,79))
        panel(ax,'abc'[j],r'$U=%.3f\ \mathrm{m\,s^{-1}}$'%q['U'],y=1.04)
        ax.plot([q['x']]*2,[-48,-30],color='white',lw=1.9)
        ax.plot([q['x']]*2,[-48,-30],color=INK,lw=.95)
        for r,(value,limits,map_) in enumerate([(q['T'],temp,cm.lajolla_r),(q['ratio'],speed,cm.oslo_r)]):
            sub=fig.add_axes([left+.005+r*.151,.236,.142,.327])
            quad(sub,uv,value,limits,map_)
            sub.set(xlim=(-5.15,5.15),ylim=(-5.15,5.15))
            sub.text(.015,.94,r'$T$' if not r else r'$|\mathbf{u}|/U$',ha='left',va='center',transform=sub.transAxes,fontsize=8.2)
        output.append(dict(operating_point=q['name'],inlet_m_s=q['U'],station_x_mm=q['x'],s_mm=q['s'],
                 T_min_K=q['T'].min(),T_max_K=q['T'].max(),peak_speed_ratio=q['ratio'].max(),
                 mean_plan_K=np.average(q['plan'],weights=A)))
    bar(fig,[.044,.146,.419,.029],cm.lajolla_r,temp,'Liquid temperature (K)')
    bar(fig,[.540,.146,.419,.029],cm.oslo_r,speed,'Speed / inlet speed',2)
    before_save(fig,'speed_variation',dest)
    return output


def base(stem,rep):
    ready(stem)
    src=R/'conduction'/(stem+'_'+rep+'_base.csv')
    case=list(csv.DictReader(src.read_text().splitlines()))
    T=np.array([float(a['base_K']) for a in case]).reshape(48,20).T
    x=np.array([float(a['x_mm']) for a in case]).reshape(48,20).T
    y=np.array([float(a['y_mm']) for a in case]).reshape(48,20).T
    assert np.max(abs(x-(18.5+7*np.arange(48))[None]))<1.e-8
    assert np.max(abs(y-(-70.3+7.4*np.arange(20))[:,None]))<1.e-8
    assert abs(T.mean()-note(stem)['base_T_avg'])<1.e-8
    return T


def directions(rep,dest,stems=('inner_coarse','counter_coarse','outer_coarse','reverse_coarse')):
    t=base('sst_coarse',rep)
    cases=[base(job,rep) for job in stems]
    values=[r-t for r in cases]
    high=max(.1,np.ceil(max(np.max(abs(v)) for v in values)*10.)/10.)
    fig=new(160,95)
    output=[]
    for j,v in enumerate(values):
        ax=fig.add_axes([.067+.482*(j%2),.585-.392*(j//2),.418,.310])
        ax.pcolormesh(np.linspace(15,351,49),np.linspace(-74,74,21),v,cmap=cm.vik,vmin=-high,vmax=high,
                      shading='flat',rasterized=True)
        ax.set_aspect('equal')
        ax.set(xlim=(15,351),ylim=(-74,74),xticks=[15,99,183,267,351],yticks=[-74,0,74])
        ax.tick_params(labelbottom=j>=2)
        if j%2==0:ax.set_ylabel('$y$ (mm)',labelpad=.8)
        if j>=2:ax.set_xlabel('$x$ (mm)',labelpad=1.)
        panel(ax,'abcd'[j],['A reversed','B reversed','C reversed','All three reversed'][j],y=1.03)
        r=cases[j]
        output.append(dict(configuration=stems[j],minimum_change_K=v.min(),maximum_change_K=v.max(),
                rms_change_K=np.sqrt(np.mean(v**2)),mean_change_K=v.mean(),
                base_min_K=r.min(),base_max_K=r.max(),reflection_difference_K=np.max(np.abs(r-t[::-1]))))
    bar(fig,[.254,.087,.492,.019],cm.vik,(-high,high),'Change in cell-base temperature (K)',2)
    before_save(fig,'direction_variation',dest)
    return output


def contact(rep,dest):
    data=[]
    for design in ('even','thick4'):
        perfect='fin_coarse_'+design
        partial='foot_coarse_'+design
        ready(perfect);ready(partial)
        a=extract(perfect+'_'+rep)
        b=extract(partial+'_'+rep)
        assert all(a[k]==b[k] for k in ('edges','owner','z','y','gaps'))
        diff=(np.asarray(b['T'])-np.asarray(a['T'])).reshape(len(a['owner']),-1).T
        with np.load(R/'interfaces'/(partial+'_'+rep)/'surface.npz') as f:
            jj=np.stack([f['jump'+str(p)] for p in a['gaps']])
            qq=np.stack([f['foot'+str(p)] for p in a['gaps']])
            assert np.max(abs(jj-.0001*qq))<1.e-6
            w=f['y']
        assert abs(jj.mean()-b['foot']*.0001/(sum(a['widths'])*.001*.148))<1.e-6
        assert abs(a['y']+3.7)<1.e-9
        data.append((design,a,b,diff,w,jj.mean(axis=1).T))
    output=[]
    fig=new(160,88)
    for j,(key,a,b,delta,y,matrix) in enumerate(data):
        union=np.r_[delta.flatten(),matrix.flatten()]
        lo=min(0.,np.floor(union.min()))
        hi=np.ceil(union.max())
        ax=fig.add_axes([.077+.484*j,.618,.398,.265])
        ax.pcolormesh(a['edges'],a['z'],delta,cmap=cm.batlow,vmin=lo,vmax=hi,shading='flat',rasterized=True)
        ax.set_aspect('equal')
        ax.set(xticks=[15,99,183,267,351],yticks=[0,50,100],xlim=(0,366),ylim=(0,115),xlabel=r'$x$ (mm)')
        if j==0:ax.set_ylabel('$z$ (mm)')
        ax.spines['bottom'].set_bounds(a['edges'][0],a['edges'][-1])
        panel(ax,'ab'[j],r'%g mm sheets, $y=-3.7$ mm'%a['widths'][0],y=1.07)
        sub=fig.add_axes([.077+.484*j,.270,.398,.192])
        sub.pcolormesh(np.arange(7),y,matrix,cmap=cm.batlow,vmin=lo,vmax=hi,shading='flat',rasterized=True)
        sub.set(xticks=np.arange(6)+.5,yticks=[-74,0,74],xlabel='Gap after cell')
        sub.set_xticklabels(a['gaps'])
        if j==0:sub.set_ylabel('$y$ (mm)')
        panel(sub,'cd'[j],'Jump at each sheet foot',y=1.047)
        bar(fig,[.080+.484*j,.096,.392,.02],cm.batlow,(lo,hi),'Temperature difference (K)',1)
        output.append(dict(size_mm=a['widths'][0],section_min_K=delta.min(),section_max_K=delta.max(),
          jump_mean_K=matrix.mean(),jump_min_K=matrix.min(),jump_max_K=matrix.max(),rise_peak_K=b['peak']-a['peak']))
    before_save(fig,'contact_variation',dest)
    return output


def verify(kind,func):
    folder=R/'conditions'
    folder.mkdir(parents=True,exist_ok=True)
    first=func('a',FIG)
    second=func('b',B)
    stem=kind+'_variation'
    assert first==second
    assert sha(FIG/(stem+'.png'))==sha(B/(stem+'.png'))
    table(folder/(kind+'.csv'),first)
    write(folder/(kind+'.json'),dict(study=first,same_pixels=True,figure=sha(FIG/(stem+'.pdf'))))
    print(kind,first,flush=True)


if __name__=='__main__':
    for study in sys.argv[1:]:
        verify(study,{'speed':speeds,'direction':directions,'contact':contact}[study])
