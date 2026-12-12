"""Independent intersections of the 3-D solver grid and the published plate cuts."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import json, sys
import numpy as np
from audit import ROOT, readj, write, table, sha


def polygon(v,axis,value):
    # All intersections with the edges of a brick or triangular prism.
    n=v.shape[1]//2
    start=np.arange(2*n)
    a=np.r_[start,np.arange(n)]
    b=np.r_[(np.arange(n)+1)%n, n+(np.arange(n)+1)%n, n+np.arange(n)]
    above=v[:,:,axis] > value + 1.e-10
    first,last=v[:,a],v[:,b]
    face,edge=np.nonzero(above[:,a]!=above[:,b])
    p,q=first[face,edge],last[face,edge]
    ratio=np.clip((value-p[:,axis])/(q[:,axis]-p[:,axis]),0.,1.)
    val=np.delete((1-ratio[:,None])*p+ratio[:,None]*q,axis,axis=1)
    counts=np.bincount(face,minlength=len(v))
    assert counts.min()>=3
    mid=np.column_stack([np.bincount(face,weights=val[:,j])/counts for j in range(2)])
    delta=val-mid[face]
    angle=np.arctan2(delta[:,1],delta[:,0])
    order=np.lexsort((angle,face))
    after=np.roll(order,-1)
    ends=np.cumsum(counts)
    after[ends-1]=order[ends-counts]
    pt=delta[order]
    next_pt=delta[after]
    areas=.5*(pt[:,0]*next_pt[:,1]-pt[:,1]*next_pt[:,0])
    return np.add.reduceat(areas,ends-counts)


def process(rep):
    path=ROOT/'review'/('plate_'+rep)
    results=readj(path/'sections.json')
    coord=np.memmap(path/'nodes.bin',dtype='<f8',mode='r').reshape(-1,3)
    links=np.memmap(path/'conn.bin',dtype='<u4',mode='r').reshape(-1,8)
    T=np.fromfile(path/'t.bin',dtype='<f8')+293.15
    with np.load(ROOT/'work'/('sst_fine_'+rep)/'mapped.npz') as mapped:
        zones=mapped['zone']
        assert np.array_equal(T,mapped['T'][zones!=5])
    expected_n=len(T)
    water=int(np.sum(zones<=3))
    report=[]
    mesh=ROOT/'work/mesh/fine.npz'
    largest=0.
    left=0
    with np.load(mesh) as m:
        vertices=m['nodes']
        # Check all reconstructed corners in the same order as the native finite volumes.
        for block in (0,1,2,3,4,6):
            local=m['conn'+str(block)]
            for j in range(0,len(local),25000):
                cells=local[j:j+25000]
                native=vertices[cells]
                rebuilt=coord[links[left+j:left+j+len(cells),:cells.shape[1]]]
                largest=max(largest,np.abs(native-rebuilt).max())
            left+=len(local)
        assert left==expected_n and largest<1e-10
        A=[[] for _ in results]
        I=[[] for _ in results]
        left=0
        for block in (0,1,2,3,4,6):
            local=m['conn'+str(block)]
            for axis in range(3):
                w=vertices[local,axis]
                hi=w.max(axis=1)
                lo=w.min(axis=1)
                del w
                for j,row in enumerate(results):
                    if row['axis']!=axis:continue
                    value=row['value']
                    select=np.flatnonzero((lo<=value+1.e-10)&(hi>value+1.e-10))
                    if not len(select):continue
                    area=polygon(vertices[local[select]],axis,value)
                    take=area>1.e-12
                    I[j].append(select[take]+left)
                    A[j].append(area[take])
            left+=len(local)
    diff_area,diff_temp,face_count=0.,0.,0
    for index,row in enumerate(results):
        ids,areas=np.concatenate(I[index]),np.concatenate(A[index])
        ref=np.fromfile(path/(str(index+1)+'.bin'),dtype='<f8').reshape(-1,2)
        assert np.array_equal(ids,ref[:,0]),(index,len(ids),len(ref))
        diff_area=max(diff_area,max(abs(areas-ref[:,1])))
        assert abs(areas.sum()-[2370.,5490.,57828.][row['axis']])<1.e-6
        if row['axis']==0 and 110<=row['value']<=285.25:
            assert abs(areas[ids<water].sum()-6*np.pi*25)<1.e-7
        if row['axis']==1 and (abs(row['value'])<=7.2 or abs(row['value'])>=70):
            assert abs(areas[ids<water].sum()-3*np.pi*25)<1.e-7
        face_count+=len(ids)
        for j,kind in enumerate(['liquid','metal']):
            sel=(ids<water) if not j else (ids>=water)
            info=row['stats'][j]
            assert sel.sum()==info['count']
            if not sel.any():
                assert info['area']==0
                continue
            t=T[ids[sel]]
            a=areas[sel]
            assert t.min()==info['min'] and t.max()==info['max']
            assert abs(a.sum()-info['area'])<1.e-6
            mean=np.average(t,weights=a)
            diff_temp=max(diff_temp,abs(mean-info['mean']))
            report.append(dict(axis='xyz'[row['axis']],level_mm=row['value'],medium=kind,
                    polygons=int(sel.sum()),area_mm2=a.sum(),minimum_K=t.min(),mean_K=mean,maximum_K=t.max()))
    assert diff_area<1e-8 and diff_temp<1e-8
    table(path/'integrals.csv',report)
    print(rep,expected_n,'volumes,',len(results),'cuts,',face_count,'polygons. Errors',largest,diff_area,diff_temp)
    return dict(elements=expected_n,plane_count=len(results),polygons=face_count,
                max_corner_mm=largest,max_area_error_mm2=diff_area,max_mean_K=diff_temp,
                report=sha(path/'integrals.csv'),ref=sha(path/'sections.json'))


if __name__=='__main__':
    a=process('a')
    b=process('b')
    assert a==b
    a['geometry_js']=sha(ROOT/'viewer/plate_mesh.js')
    write(ROOT/'results/verification/plate_cuts.json',a)
