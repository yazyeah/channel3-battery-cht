"""Fixed-mass thickness perturbations on a complete discrete response surface."""
from __future__ import annotations

import argparse
import csv
import gzip
import math
from pathlib import Path
from itertools import permutations

import numpy as np
from audit import ROOT,sha,readj,write

GAPS=(1,3,5,7,9,11)
MOVES=[(a,b) for a,b in permutations(range(6),2)]
COUNTS=9331
DESIGNS=32661


def select(mm,nz,released):
    """Use the independently exported screen and embedded client data when available."""
    folder=ROOT/'results/screen'/f'tailored{mm}'
    source=(ROOT/f'data/design/tailored{mm}_{nz}.csv.gz' if released else folder/f'candidates_{nz}.csv.gz')
    with gzip.open(source,'rt',encoding='ascii') as fp:
        raw=np.loadtxt(fp,delimiter=',',skiprows=1)
    digits=(raw[:,:6]*20/mm-16).round().astype(int)
    assert np.max(abs((digits+16)*mm/20-raw[:,:6]))<1.e-10
    assert digits.min()==0 and digits.max()==8
    assert np.all(digits.sum(axis=1)==24)
    assert len(digits)==DESIGNS and raw.shape==(DESIGNS,12)
    if nz==48 and not released:
        packed=np.fromfile(folder/'chart.bin',dtype='<f8').reshape(-1,6)
        assert np.array_equal(packed[:,1:],raw[:,6:11])
        assert np.array_equal(packed[:,0],digits@9**np.arange(6))
        assert readj(folder/'client.json')['data']==sha(folder/'chart.bin')
    assert math.isclose(np.max(np.abs(raw[:,9]+raw[:,10]-137.24928)),0.,abs_tol=1.e-6)
    return digits,raw[:,6:8],source


def array_map(digits,values):
    slots=9**np.arange(6)
    codes=digits@slots
    assert np.unique(codes).size==len(codes)
    centres=np.flatnonzero((digits.min(axis=1)>0)&(digits.max(axis=1)<8))
    assert len(centres)==COUNTS
    lookup=np.full(9**6,-1,dtype=int)
    lookup[codes]=np.arange(len(codes))
    # A step goes from sheet a to sheet b. Include the specified, unperturbed centre.
    offsets=np.array([0]+[slots[b]-slots[a] for a,b in MOVES])
    ids=lookup[codes[centres,None]+offsets[None,:]]
    assert ids.min()>=0 and len(np.unique(offsets))==31
    assert np.array_equal(ids[:,0],centres)
    temperatures=values[ids]
    return centres,ids,temperatures.max(axis=1)


def redirect(path,mm):
    """Construct the same neighbourhoods by operating directly on physical gauges."""
    records={}
    nperm=0
    with gzip.open(path,'rt',encoding='ascii') as f:
        for row in csv.DictReader(f):
            thickness=tuple(round(float(row['t'+str(i)+'_mm'])*100) for i in GAPS)
            assert sum(thickness)==600*mm and thickness not in records
            records[thickness]=(float(row['peak_K']),float(row['spread_K']))
    bound=(85*mm,115*mm)
    results={}
    q=5*mm
    for t in records:
        if min(t)<bound[0] or max(t)>bound[1]:continue
        tests=[records[t]]
        for i in range(6):
            for j in range(6):
                if i==j:continue
                w=list(t)
                w[i]-=q
                w[j]+=q
                tests.append(records[tuple(w)])
                nperm+=1
        results[t]=(max(s[0] for s in tests),max(s[1] for s in tests))
    assert len(results)==COUNTS and nperm==COUNTS*30
    return results


def analyse(mm,nz,released):
    keys,values,path=select(mm,nz,released)
    centres,ids,worst=array_map(keys,values)
    # Inclusion-exclusion. Each centre must allow all 30 distinct perturbations.
    assert len(centres)==sum((-1)**k*math.comb(6,k)*math.comb(23-7*k,5) for k in range(3))
    direct=redirect(path,mm)
    gauges=(keys+16)*5*mm
    assert np.array_equal(worst,np.array([direct[tuple(t)] for t in gauges[centres]]))
    def record(j):
        i=int(centres[j])
        local=values[ids[j]]
        outcomes=[]
        for c in range(2):
            h=int(local[:,c].argmax())
            a,b=MOVES[h-1] if h else (-1,-1)
            outcomes.append(dict(worst=float(worst[j,c]),donor=GAPS[a] if a>=0 else 0,
                 receiver=GAPS[b] if b>=0 else 0,neighbour_widths=(gauges[ids[j,h]]/100).tolist()))
        return dict(gauges=(gauges[i]/100).tolist(),peak=float(values[i,0]),spread=float(values[i,1]),
                    worst_peak=outcomes[0],worst_spread=outcomes[1],responses=local.tolist())
    equal=np.flatnonzero((keys[centres]==4).all(1))
    assert len(equal)==1
    others=[]
    for c in range(2):
        criterion=lambda x:(x[c],x[1-c])
        compare=lambda j:(*criterion(worst[j]),*criterion(values[centres[j]]),*keys[centres[j]])
        j=min(range(len(centres)),key=compare)
        i=min(range(len(centres)),key=lambda k:(*criterion(values[centres[k]]),*keys[centres[k]]))
        # Check the discrete optimum, including the tie-breaking order.
        assert worst[j,c]==min(v[c] for v in direct.values())
        assert worst[j,c]<=worst[i,c] and worst[j,c]<=worst[equal[0],c]
        best=record(j)
        best.update(ties=int(np.sum(worst[:,c]==worst[j,c])))
        others.append(dict(smallest_nominal=record(i),smallest_worst=best))
    status=dict(nominal_mm=mm,nz=nz,centres=len(centres),states_per_centre=ids.shape[1],
          input_sha256=sha(path),uniform=record(int(equal[0])),peak=others[0],spread=others[1])
    print(mm,nz,'worst at equal gauges',worst[equal[0]])
    for name in ('peak','spread'):
        a=status[name]['smallest_nominal']
        b=status[name]['smallest_worst']
        print(name,a[name],a['worst_'+name]['worst'],'->',b['worst_'+name]['worst'],b['gauges'],'ties',b['ties'])
    return status


def draw(studies,output):
    """Show the two worst-case optima. Rows identify donors, columns recipients."""
    from plates import new,cm,plt,save,INK,panel
    import matplotlib as mpl
    n=len(studies)
    fig=new(166,64*n)
    for row,study in enumerate(studies):
        mm=study['nominal_mm']
        for col,metric in enumerate(['peak','spread']):
            info=study[metric]['smallest_worst']
            values=np.asarray(info['responses'])[:,col]
            d=np.zeros((6,6))
            for val,(a,b) in zip(values[1:],MOVES):d[a,b]=1.e3*(val-values[0])
            assert abs(d.max()-1.e3*(info['worst_'+metric]['worst']-info[metric]))<1.e-7
            norm=mpl.colors.Normalize(-math.ceil(abs(d).max()/10.)*10.,math.ceil(abs(d).max()/10.)*10.)
            start=.069+.488*col
            ypos=(n-1-row+.184)/n
            ax=fig.add_axes([start,ypos,.326,.661/n])
            ax.imshow(d,origin='upper',interpolation='nearest',aspect='auto',norm=norm,cmap=cm.vik)
            for (a,b),v in np.ndenumerate(d):
                if a==b:
                    ax.add_patch(mpl.patches.Rectangle((b-.5,a-.5),1.,1.,fc='#E7EBEE',ec='none'))
                    ax.text(b,a,'–',ha='center',va='center',color=INK)
                    continue
                rgb=cm.vik(norm(v))[:3]
                color='white' if np.dot(rgb,(.213,.715,.072))<.51 else INK
                shown=str(round(v)).replace('-','−') if abs(v)>=.5 else '0'
                ax.text(b,a,shown,ha='center',va='center',fontsize=7.65,color=color)
            ax.set(xticks=range(6),yticks=range(6),xticklabels=GAPS,yticklabels=GAPS,
                   xlabel='Gap receiving metal',ylabel='Gap giving metal')
            ax.tick_params(length=0)
            for s in ax.spines.values():s.set_visible(False)
            title=['Change in peak','Change in range'][col]
            panel(ax,'abcd'[2*row+col],title+', '+str(6*mm)+' mm total',-.07,1.055)
            box=fig.add_axes([start+.018+.326,ypos,.015,.661/n])
            bar=fig.colorbar(mpl.cm.ScalarMappable(norm=norm,cmap=cm.vik),cax=box,ticks=np.linspace(norm.vmin,norm.vmax,5))
            bar.ax.set_title('mK',fontsize=8.2,pad=4)
            bar.ax.tick_params(labelsize=7.8,length=2.3)
            bar.outline.set_visible(False)
    save(fig,'robustness',output)


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--released',action='store_true')
    cli.add_argument('--output',type=Path,default=ROOT/'report/figures')
    cli.add_argument('--masses',type=int,nargs='+',choices=(1,4),default=[1,4])
    p=cli.parse_args()
    records=[]
    for mm in p.masses:
        dest=ROOT/'results/screen'/f'tailored{mm}'
        dest.mkdir(parents=True,exist_ok=True)
        for nz in (24,48):
            result=analyse(mm,nz,p.released)
            if p.released:
                assert result==readj(ROOT/f'data/design/tolerance{mm}_{nz}.json')
            write(dest/f'tolerance_{nz}.json',result)
            if nz==48:records.append(result)
    if p.output==ROOT/'report/figures' and p.masses!=[1,4]:raise ValueError('Partial study')
    draw(records,p.output)
