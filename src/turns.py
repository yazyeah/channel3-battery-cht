"""Where is the maximum velocity? Examine the actual control volumes at two final turns."""
import csv
import gc
import json
import sys
from pathlib import Path
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
from plates import Data,ROOT,new,save,FIG,cm,BRANCHES,panel,INK
from closure import mid_plane
from audit import readj,table,sha

DIR=ROOT/'results/turns'


class Sections:
    def __init__(self,job):
        self.work=ROOT/'work'/job
        mesh=readj(self.work/'config.json')['mesh']
        g=ROOT/'work'/'mesh'/mesh
        self.info=readj(g.with_suffix('.json'))
        self.stats=readj(ROOT/'results'/job/'summary.json')
        assert self.stats['tests_failed']==0
        self.data=np.load(self.work/'mapped.npz')
        self.mesh=np.load(g.with_suffix('.npz'))
        self.nf=self.info['nflu']
        self.offset=np.cumsum([0]+[p['pipe_hex'] for p in self.info['profiles'].values()])
        self.uv=self.mesh['uv'][self.mesh['quads'][:self.nf]]
        self.centre=self.uv.mean(axis=1)
        vel=self.data['vel'][:self.offset[-1]]
        self.speed=np.sqrt((vel[:,0]**2+vel[:,1]**2)+vel[:,2]**2)
        assert abs(self.speed.max()-self.stats['vmax'])<1e-10
        self.slabs=lambda key:Data.slabs(self,key)

    def close(self):
        self.data.close()
        self.mesh.close()


def sample(stem,rep):
    job=stem+'_'+rep
    d=Sections(job)
    polygons,ids,area=mid_plane(d)
    centres=d.data['xyz']
    rows=[]
    samples=[]
    for j,k in enumerate(BRANCHES):
        x0,_,h=BRANCHES[k]
        s,xy,v,blocks=d.slabs(k)
        profile=d.info['profiles'][k]
        faces=np.asarray(profile['stations_mm'])
        end=faces[-1]-(79-h-10.)
        rel=s-end
        start=-5*np.pi
        assert np.min(abs(faces-end))<1e-10 and np.min(abs(faces-end-start))<1e-10
        sep=(rel>=start)&(rel<0)
        downstream=rel>0.
        active=blocks[sep]
        after=blocks[downstream]
        record=dict(grid=stem.replace('sst_',''),passage=k.upper(),n_liquid=int(d.offset[-1]),n_section=d.nf)
        for prefix,mask in [('bend',active),('leg',after),('full',blocks)]:
            target=int(mask.ravel()[d.speed[mask].argmax()])
            slab=(target-d.offset[j])//d.nf
            record[prefix+'_peak']=d.speed[target]
            record[prefix+'_s']=rel[slab]
            for key,u in zip('xyz',centres[target]):
                record[prefix+'_'+key]=u
            assert abs(centres[target,2]+7.5)<1.e-6
        if k!='a':
            centre=np.array([x0,-h])
            sel=(ids>=d.offset[j])&(ids<d.offset[j+1])
            pol=polygons[sel]-centre
            # Unrelated parts of the passage are excluded by both the arc-length
            # conditions and the physical limits of this close-up.
            index=ids[sel]
            near=(rel[(index-d.offset[j])//d.nf]>-34.)&(pol[:,:,0].min(1)<20.1)
            chosen=index[near]
            record['peak_in_figure']=max(d.speed[chosen])
            assert record['peak_in_figure']==record['full_peak']
            target=int(chosen[d.speed[chosen].argmax()])
            peak=centres[target,:2]-centre
            assert (-6<peak[0]<20) and (-20<peak[1]<6)
            assert np.max(d.speed[chosen])<.260
            samples.append((pol[near],d.speed[chosen],peak))
        else:
            record['peak_in_figure']=''
        rows.append(record)
    if stem.startswith('sst_'):
        source=ROOT/'results'/job/'stations.csv'
        stats=list(csv.DictReader(source.read_text().splitlines()))
        for k,line in zip(BRANCHES,rows):
            s=[q for q in stats if q['branch']==k.upper()]
            rel=np.array([float(p['s_mm']) for p in s])-(d.info['profiles'][k]['stations_mm'][-1]-(79-BRANCHES[k][-1]-10))
            vel=np.array([float(p['Umax_m_s']) for p in s])
            assert abs(max(vel)-line['full_peak'])<1e-11
            assert abs(max(vel[(rel>=-5.*np.pi)&(rel<0)])-line['bend_peak'])<1e-11
            assert abs(max(vel[rel>0])-line['leg_peak'])<1e-11
    assert abs(max(r['full_peak'] for r in rows)-d.stats['vmax'])<1e-10
    d.close()
    return rows,samples


def make(stems,rep):
    records=[]
    saved={}
    n=len(stems)
    assert n in [3,4]
    w=160.
    h=128. if n==3 else 105.
    f=new(w,h)
    norm=Normalize(0.,.26)
    colour=cm.lipari
    sm=ScalarMappable(norm=norm,cmap=colour)
    left=.083
    gap=.040 if n==3 else .033
    wid=(.98-left-(n-1)*gap)/n
    tall=wid*w/h
    for col,stem in enumerate(stems):
        data,cut=sample(stem,rep)
        records+=data
        print('turns',stem,[(r['passage'],round(r['full_peak'],6),round(r['full_s'],4)) for r in data],flush=True)
        for row,k in enumerate('bc'):
            points,mag,centre=cut[row]
            saved[stem+'_'+k+'_polygons']=points
            saved[stem+'_'+k+'_speeds']=mag
            saved[stem+'_'+k+'_peak']=centre
            x=left+col*(wid+gap)
            y=1.-.079-tall-(tall+.047)*row
            ax=f.add_axes([x,y,wid,tall])
            ax.add_collection(PolyCollection(points,array=mag,norm=norm,cmap=colour,edgecolors='none',linewidths=0.,rasterized=True,antialiaseds=False))
            ax.set(xlim=(-6,20),ylim=(-20,6),xticks=[-5,0,5,10,15,20],yticks=[-20,-15,-10,-5,0,5])
            ax.spines[['top','right']].set_visible(True)
            ax.set_aspect('equal')
            if col:ax.tick_params(labelleft=False)
            else:ax.set_ylabel(r'$y-y_{\rm leg}$ (mm)')
            if row==0:
                ax.tick_params(labelbottom=False)
                label=['Coarse','Medium','Fine','Fluid only'][col]
                panel(ax,chr(97+col),label,y=1.038)
            else:
                ax.set_xlabel(r'$x-x_p$ (mm)',labelpad=.4)
            ax.tick_params(labelsize=7.6,pad=1.5,length=2)
            ax.text(.90,.10,k.upper(),weight='bold',color=INK,va='center',ha='center',fontsize=11,transform=ax.transAxes)
            ax.plot(centre[0],centre[1],'o',mec='white',mfc='none',ms=7.,mew=1.7)
            ax.plot(centre[0],centre[1],'o',mec=INK,mfc='none',ms=7.,mew=.85)
        del cut
        gc.collect()
    cb=f.add_axes([.35,.070,.523,.023])
    key=f.colorbar(sm,cax=cb,ticks=[0.,.05,.10,.15,.20,.25],orientation='horizontal')
    key.outline.set_linewidth(.5)
    key.ax.tick_params(length=2,labelsize=8,pad=1.5)
    f.text(.329,.082,'Speed (m s$^{-1}$)',size=8.7,ha='right',va='center',color=INK)
    f.canvas.draw()
    renderer=f.canvas.get_renderer()
    # Text and colour scale must stay wholly below the last row of section plots.
    boxes=[ax.get_tightbbox(renderer) for ax in f.axes]
    assert min(b.y0 for b in boxes[:-1])>boxes[-1].y1+3.
    assert min(b.y0 for b in boxes[0:2*n:2])>max(b.y1 for b in boxes[1:2*n:2])+2.
    for j in range(2,2*n,2):
        assert max(b.x1 for b in boxes[j-2:j])<min(b.x0 for b in boxes[j:j+2])
    bb=f.get_tightbbox(renderer)
    assert bb.x0>0 and bb.y0>0 and bb.x1<f.get_figwidth() and bb.y1<f.get_figheight(),bb
    out=FIG if rep=='a' else ROOT/'review/appendix_b'
    table(DIR/('turns_'+rep+'.csv'),records)
    np.savez(DIR/('turns_'+rep+'.npz'),**saved)
    save(f,'last_turns',out)
    return records


def main():
    DIR.mkdir(exist_ok=True,parents=True)
    stems=['sst_coarse','sst_medium','sst_fine']
    if '--flow' in sys.argv:
        stems.append('flow4')
        assert max(readj(ROOT/'results/paired/flow4/all_fields.json').values())<1.e-9
    r1=make(stems,'a')
    r2=make(stems,'b')
    assert r1==r2
    with np.load(DIR/'turns_a.npz') as x,np.load(DIR/'turns_b.npz') as y:
        assert all(np.array_equal(x[k],y[k]) for k in x.files)
    assert sha(FIG/'last_turns.png')==sha(ROOT/'review/appendix_b/last_turns.png')
    print(len(r1),'passage results, identical fields and figures')
    result=dict(levels=stems,values=sha(DIR/'turns_a.csv'),figure=sha(FIG/'last_turns.pdf'))
    (DIR/'study.json').write_text(json.dumps(result,indent=2))


if __name__=='__main__':main()
