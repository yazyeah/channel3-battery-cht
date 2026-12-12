"""Conservative width-scaled diagram of the signed heat paths."""
import sys,math
import numpy as np
from pathlib import Path
from matplotlib.path import Path as MPath
from matplotlib.patches import PathPatch,Rectangle,Polygon
from audit import ROOT,readj
from plates import INK,new,save,FIG,plt

def diagram(job,out=FIG):
    d=readj(ROOT/'results'/job/'summary.json')
    assert not d['tests_failed']
    q=d['qgen']; air=d['qambient_cells']; base=d['qcontact']; uptake=d['qfluid']
    gain=-d['qambient_plate']
    assert abs(q-base-air)<1e-5 and abs(base+gain-uptake)<1e-5 and gain>0.
    source='#944226';toair='#EAB884';dest='#1F4969';blue='#97BDD2'
    jade='#76BCB2'; green='#07564D';ochre='#A75925'
    fig=new(160,52)
    a=fig.add_axes([0,0,1,1])
    a.set(xlim=(0,160),ylim=(0,52))
    a.axis('off')
    def ribbon(x1,y1,x2,y2,h,col):
        l=(x2-x1)*.43
        pts=[(x1,y1),(x1+l,y1),(x2-l,y2),(x2,y2),(x2,y2+h),(x2-l,y2+h),(x1+l,y1+h),(x1,y1+h),(x1,y1)]
        path=MPath(pts,[1,4,4,4,2,4,4,4,79])
        a.add_patch(PathPatch(path,fc=col,ec='none',lw=0))
    def end(x,y,w,c):
        a.add_patch(Polygon([(x-.08,y),(x+3.,y+.5*w),(x-.08,y+w)],fc=c,ec='none'))
    def text(x,y,msg,bold=False,ha='center',size=8.8,color=INK):
        a.text(x,y,msg,ha=ha,va='center',fontsize=size,color=color,weight='bold' if bold else 'normal')
    scale=.213
    left=29
    ycell=11.1
    yp=4.9
    ys=36.1
    bb=scale*base
    gg=scale*gain
    aa=scale*air
    uu=scale*uptake
    ribbon(left,ycell+bb,124,ys,aa,toair)
    end(124,ys,aa,toair)
    ribbon(left,ycell,80,yp,bb,blue)
    ribbon(82,yp,124,yp,uu,jade)
    end(124,yp,uu,jade)
    a.add_patch(Rectangle((left-1.8,ycell),1.8,q*scale,fc=source,lw=0))
    a.add_patch(Rectangle((80,yp),2.,uu,fc=dest,lw=0))
    # A small gain enters the metal from the surrounding air.
    ribbon(97,30.,81,yp+bb,gg,ochre)
    a.plot([97.,98.4],[30.+gg*.5,30.+gg*.5],lw=1.,color=ochre)
    a.annotate('',xy=(81.25,yp+bb+.13),xytext=(84.7,yp+bb+.7),arrowprops=dict(arrowstyle='-|>',color=ochre,lw=.7,shrinkA=0,shrinkB=0))
    text(24,28.1,'Cell source',True,'right')
    text(24,22.5,f'{q:.3f} W',False,'right')
    text(53,20.2,'Through base',True)
    text(53,14.5,f'{base:.3f} W')
    text(130,44.,'To air',True,'left')
    text(130,38.6,f'{air:.3f} W',False,'left')
    text(130,17.2,'To coolant',True,'left')
    text(130,11.5,f'{uptake:.3f} W',False,'left')
    text(81,2.,'Plate',True,size=8.2)
    text(100,30.2,f'From air  {gain:.3f} W',False,'left',8.5,ochre)
    for x,y,c in [(96,41.4,'#9F5826'),(67,12.9,'#184567'),(102,14.36,green)]:
        a.annotate('',xy=(x+4.,y),xytext=(x-4.,y),arrowprops=dict(arrowstyle='-|>',color=c,lw=.9))
    save(fig,'budget',out)
if __name__=='__main__':diagram(*sys.argv[1:])

