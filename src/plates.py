"""Source geometry, mesh and local fields for publication. Dimensions are in mm."""
import sys, json
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch
from matplotlib.collections import PolyCollection, LineCollection
from matplotlib.ticker import MultipleLocator
from cmcrameri import cm
from geometry import ROOT,BRANCHES,centreline
FIG=ROOT/'report'/'figures'
FIG.mkdir(exist_ok=True,parents=True)
INK='#142737'
COL=['#215777','#127D71','#B95822']
AL='#A6B8C3'
TEAL='#006E70'
MM=1/25.4
mpl.rcParams.update({
    'font.family':['Times New Roman','DejaVu Serif'],'mathtext.fontset':'stix','font.size':8.5,
    'text.color':INK,'axes.labelcolor':INK,'axes.edgecolor':INK,'axes.linewidth':.55,
    'axes.labelsize':8.5,'axes.titlesize':9,'axes.titleweight':'normal','axes.titlepad':4.,
    'axes.spines.right':False,'axes.spines.top':False,'axes.unicode_minus':True,
    'xtick.labelsize':8,'ytick.labelsize':8,'xtick.color':INK,'ytick.color':INK,
    'xtick.major.width':.55,'ytick.major.width':.55,'xtick.major.size':2.6,'ytick.major.size':2.6,
    'xtick.major.pad':2.5,'ytick.major.pad':2.5,'legend.fontsize':8,'legend.frameon':False,
    'figure.dpi':160,'savefig.dpi':480,'savefig.facecolor':'white','pdf.fonttype':42,'ps.fonttype':42,
    'svg.fonttype':'none','svg.hashsalt':'channel3','patch.linewidth':.48,'axes.labelpad':2.0})
def new(w,h):
    return plt.figure(figsize=(w*MM,h*MM))
def panel(ax,label,title,x=0,y=1.04):
    ax.text(x,y,r'$\mathbf{'+label+r'}$'+'   '+title,transform=ax.transAxes,fontsize=9.1,
            ha='left',va='bottom',clip_on=False)
def save(fig,name,folder=FIG):
    out=Path(folder)
    out.mkdir(parents=True,exist_ok=True)
    for ext in ['pdf','svg','png']:
        meta={} if ext=='png' else ({'CreationDate':None} if ext=='pdf' else {'Date':None})
        fig.savefig(out/(name+'.'+ext),metadata=meta)
    plt.close(fig)
    print('Wrote',out/name,flush=True)
def arrow(ax,p,q,color=INK,**kw):
    ax.add_patch(FancyArrowPatch(p,q,arrowstyle='-|>',mutation_scale=9,shrinkA=0,shrinkB=0,
                        color=color,lw=.8,**kw))
def band(ax,k,colour,alpha=1.):
    p,t,_=centreline(k,1.5,30)
    p1=p+5*np.c_[-t[:,1],t[:,0]]
    p2=p-5*np.c_[-t[:,1],t[:,0]]
    ax.fill(*np.vstack([p1,p2[::-1]]).T,color=colour,edgecolor=None,lw=0,alpha=alpha)
def architecture():
    fig=new(160,68)
    a=fig.add_axes([.069,.185,.481,.70])
    a.set_aspect('equal')
    a.add_patch(Rectangle((0,-79),366,158,facecolor='#EBF0F3',edgecolor=INK))
    for i,k in enumerate(BRANCHES):
        xp,xr,h=BRANCHES[k]
        band(a,k,COL[i])
        a.text(xp,85,k.upper(),color=COL[i],fontsize=8.5,weight='bold',ha='center',va='bottom')
        arrow(a,(100,h),(129,h),'white')
        arrow(a,(271,-h),(242,-h),'white')
    a.plot([15,351,351,15,15],[-74,-74,74,74,-74],dashes=(3,2),color=INK,lw=.5)
    a.text(188,0,'Cell footprint',va='center',ha='center')
    a.text(359,86,'Three inlets',ha='right',va='bottom')
    a.text(359,-89,'Three outlets',ha='right',va='top')
    a.set(xlim=(0,366),ylim=(-108,110),xlabel='$x$ (mm)',ylabel='$y$ (mm)',
          xticks=[0,100,200,300,366],yticks=[-79,-40,0,40,79])
    a.spines.left.set_bounds(-79,79)
    panel(a,'a','Channel 3 at $z=-7.5$ mm')
    b=fig.add_axes([.641,.185,.346,.70])
    b.set_aspect('equal')
    b.add_patch(Rectangle((0,-15),366,15,facecolor=AL,edgecolor=INK))
    for i in range(12):
        b.add_patch(Rectangle((15+28*i,0),28,115,facecolor=['#DFE9EE','#C3D5DE'][i%2],edgecolor=INK,lw=.42))
        b.text(29+28*i,58,str(i+1),ha='center',va='center',fontsize=7.25)
    for i,(x,_,_) in enumerate(BRANCHES.values()):
        b.add_patch(plt.Circle((x,-7.5),5,color=COL[i],lw=0))
    b.annotate('Cold plate',xy=(230,-8),xytext=(270,-55),ha='center',va='center',
               arrowprops=dict(arrowstyle='-',lw=.55,color=INK))
    b.set(xlim=(0,366),ylim=(-76,160),xticks=[0,100,200,300,366],yticks=[0,55,115],
          ylabel='$z$ (mm)',xlabel='$x$ (mm)')
    b.spines.left.set_bounds(-15,115)
    panel(b,'b','Stack from the outlet side',y=1.195)
    save(fig,'architecture')

def grid_triplet():
    fig=new(160,61)
    for j,lev in enumerate(['coarse','medium','fine']):
        ax=fig.add_axes([.009+.334*j,.124,.314,.774])
        g=ROOT/'work'/'mesh'/lev
        info=json.loads(g.with_suffix('.json').read_text())
        with np.load(g.with_suffix('.npz')) as data:
            coords=data['uv'][data['quads']]
            nf=info['nflu']
        for arr,fc,ec in [(coords[nf:],'#F4E4D5','#966033'),(coords[:nf],'#E5EFF3','#113F62')]:
            ax.add_collection(PolyCollection(arr,fc=fc,ec=ec,lw=.31,antialiaseds=True))
        ax.set(xlim=(-7.6,7.6),ylim=(-7.6,6.9),aspect='equal')
        ax.axis('off')
        n,nr=info['settings'][:2]
        panel(ax,'abc'[j],lev.capitalize()+f'  ·  {nf} fluid cells')
        h0,h1=info['first_layer_range_mm']
        ax.text(.5,-.04,f'{nr} layers, {1000*h0:.1f}–{1000*h1:.1f} µm',
                ha='center',va='top',transform=ax.transAxes,fontsize=8.1)
    save(fig,'grid_triplet')

class Data:
    def __init__(self,job):
        self.job=job
        self.work=ROOT/'work'/job
        self.path=ROOT/'results'/job
        self.cfg=json.loads((self.work/'config.json').read_text())
        self.g=ROOT/'work'/'mesh'/self.cfg['mesh']
        self.info=json.loads(self.g.with_suffix('.json').read_text())
        self.mesh=np.load(self.g.with_suffix('.npz'))
        self.data=np.load(self.work/'mapped.npz')
        self.wall=np.load(self.work/'walls.npz')
        self.stats=json.loads((self.path/'summary.json').read_text())
        assert self.stats['tests_failed']==0
        self.T=self.data['T']
        self.nf=self.info['nflu']
        self.uv=self.mesh['uv'][self.mesh['quads'][:self.nf]]
        self.offset=np.cumsum([0]+[c['pipe_hex'] for c in self.info['profiles'].values()])
        self.vel=self.data['vel']
        self.speed=np.linalg.norm(self.vel,axis=1)
        self.p=self.data['p']
        self.centre=self.uv.mean(axis=1)
    def slabs(self,k):
        profile=self.info['profiles'][k]
        j=list(BRANCHES).index(k)
        pos=np.array(profile['centre_mm'])
        dist=np.array(profile['stations_mm'])
        v=np.diff(pos,axis=0)
        v/=np.linalg.norm(v,axis=1,keepdims=True)
        return (dist[:-1]+dist[1:])/2,(pos[:-1]+pos[1:])/2,v,np.arange(self.offset[j],self.offset[j+1]).reshape(-1,self.nf)
    def slices(self):
        s,p,v,ids=self.slabs('b')
        # Inner turn at far end of B, from first long leg to the returning long leg.
        x0,x1,h=BRANCHES['b']
        start=79-h-10+5*np.pi+x1-x0-20
        quarter=5*np.pi
        sep=2*(h-10)
        requested=[start-22,start+quarter*.5,start+quarter+4,
                   start+quarter+sep-4,start+quarter*1.5+sep,start+quarter*2+sep+22]
        for j,t in enumerate(requested):
            i=np.argmin(abs(s-t))
            yield j,s[i],p[i],v[i],ids[i]
    def close(self):
        self.mesh.close()
        self.data.close()
        self.wall.close()
def locator(d,out):
    fig=new(160,52)
    ax=fig.add_axes([.079,.251,.569,.685])
    for i,k in enumerate(BRANCHES):band(ax,k,COL[i],1. if k=='b' else .22)
    ax.set(xlim=(12,355),ylim=(-67,67),xticks=[20,100,180,260,340],yticks=[-59,0,59],
           xlabel='$x$ (mm)',ylabel='$y$ (mm)')
    for i,s,p,v,idx in d.slices():
        n=np.array([-v[1],v[0]])
        xy=p+np.array([-1,1])[:,None]*n*10.2
        ax.plot(*xy.T,lw=1.2,color=INK)
        x,y=p+18*n
        if i in (1,4):y+=5*np.sign(y)
        ax.text(x,y,str(i+1),ha='center',va='center',weight='bold',fontsize=8.3)
    for sign in [1,-1]:arrow(ax,(158-10*sign,39*sign),(158+10*sign,39*sign),'white')
    ax2=fig.add_axes([.718,.10,.265,.803])
    ax2.axis('off')
    ax2.text(.03,.97,'B     Return bends',ha='left',weight='bold',color=TEAL)
    ax2.text(.03,.80,'Cut',ha='left',weight='bold')
    ax2.text(.32,.80,'$s$ (mm)',ha='center')
    ax2.text(.70,.80,'$x, y$ (mm)',ha='center')
    for i,s,p,v,idx in d.slices():
        h=.66-.126*i
        ax2.text(.07,h,str(i+1),ha='center')
        ax2.text(.32,h,f'{s:.1f}',ha='center')
        ax2.text(.72,h,f'{p[0]:.1f}, {p[1]:.1f}'.replace('-','−'),ha='center')
    save(fig,'locator',out)
def bends(d,out):
    data=list(d.slices())
    # Cross-plane velocity projected onto a leftward in-plane normal and vertical.
    arr=[]
    for j,s,p,v,idx in data:
        n=np.array([-v[1],v[0]])
        vc=np.c_[d.vel[idx,:2]@n,d.vel[idx,2]]
        arr.append(dict(T=d.T[idx],speed=d.speed[idx],s=s,vc=vc))
    for field,cmap,span,title in [('speed',cm.batlow,(0.,.26),'Speed (m s$^{-1}$)'),
                                    ('T',cm.lajolla_r,(293.15,296.20),'Coolant temperature (K)')]:
        lo=min(row[field].min() for row in arr)
        hi=max(row[field].max() for row in arr)
        print('Return',d.job,field,lo,hi)
        fig=new(160,106)
        for j,row in enumerate(arr):
            i,k=divmod(j,3)
            ax=fig.add_axes([.052+.282*k,.549-.451*i,.248,.361])
            pc=PolyCollection(d.uv,array=row[field],cmap=cmap,clim=span,lw=.13,ec='face')
            ax.add_collection(pc)
            ax.add_patch(plt.Circle((0,0),5.04,fill=False,color=INK,lw=.43))
            ax.set(xlim=(-5.12,5.12),ylim=(-5.12,5.12),xticks=[-5,0,5],
                   yticks=[-5,0,5],aspect='equal')
            if field=='speed':
                sel=np.flatnonzero(np.linalg.norm(d.centre,axis=1)<4.65)
                order=np.argsort(np.square(d.centre[sel]).sum(axis=1))
                take=[]
                for l in sel[order]:
                    if not take or np.min(np.linalg.norm(d.centre[l]-d.centre[take],axis=1))>.82:take.append(l)
                for col,width in [('white',.007),(INK,.0041)]:
                    ax.quiver(*d.centre[take].T,*row['vc'][take].T,angles='xy',scale_units='xy',
                         scale=.060,pivot='mid',color=col,width=width,headwidth=3.6,headlength=4.3,minlength=.08)
            if not k:ax.set_ylabel('$z+7.5$ (mm)')
            else:ax.set_yticklabels([])
            if i:ax.set_xlabel('$n$ (mm)')
            else:ax.set_xticklabels([])
            ax.set_title(f'Cut {j+1}     $s={row["s"]:.1f}$ mm',fontsize=8.5)
        cax=fig.add_axes([.891,.208,.017,.597])
        cb=fig.colorbar(pc,cax=cax,extend=('both' if lo<span[0] and hi>span[1] else
                                 'min' if lo<span[0] else 'max' if hi>span[1] else 'neither'))
        cb.set_label(title,labelpad=4.)
        if field=='speed':cb.set_ticks([0,.05,.1,.15,.2,.25])
        else:cb.set_ticks([293.5,294.,294.5,295.,295.5,296.])
        save(fig,'bend_'+field,out)
    np.savez(Path(out)/'sections.npz' if Path(out)!=FIG else d.path/'sections.npz',
             **{k:np.stack([row[k] for row in arr]) for k in arr[0]})
if __name__=='__main__':
    what=sys.argv[1]
    if what in ('all','cad'):
        architecture()
        grid_triplet()
    if what in ('all','bends'):
        d=Data(sys.argv[2])
        out=sys.argv[3] if len(sys.argv)>3 else FIG
        locator(d,out)
        bends(d,out)
        d.close()

