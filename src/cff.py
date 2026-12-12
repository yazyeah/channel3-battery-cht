"""Independent readback of Fluent CFF files. Cell numberings never assumed to coincide."""
from pathlib import Path
import json, re
import numpy as np
import h5py
from scipy.spatial import cKDTree

def topology(group):
    names=group['name'][0].decode().split(';')
    return {name: dict(start=int(group['minId'][i])-1,stop=int(group['maxId'][i]),id=int(group['id'][i])) for i,name in enumerate(names)}

def read_field(group,key,start,stop):
    target=None
    covered=0
    for d in group['SV_'+key].values():
        off=int(d.attrs['minId'][0])-1
        lo=max(off,start)
        hi=min(stop,off+len(d))
        if lo>=hi:continue
        if target is None:
            target=np.empty((stop-start,)+d.shape[1:],dtype=np.float64)
        target[lo-start:hi-start]=d[lo-off:hi-off]
        covered+=hi-lo
    if covered!=stop-start:
        raise ValueError((key,start,stop,covered))
    return target

class Pair:
    def __init__(self,case):
        self.case=Path(case)
        self.mesh=h5py.File(self.case,'r')
        self.data=h5py.File(self.case.with_name(self.case.name.replace('.cas.h5','.dat.h5')),'r')
        self.m=self.mesh['meshes/1']
        self.ct=topology(self.m['cells/zoneTopology'])
        self.ft=topology(self.m['faces/zoneTopology'])
        self.nc=max(z['stop'] for z in self.ct.values())
        self.nf=max(z['stop'] for z in self.ft.values())
        self.sol=self.data['results/1/phase-1']
        self._coords=None
    def close(self):
        self.mesh.close()
        self.data.close()
    def __enter__(self):return self
    def __exit__(self,*args):self.close()
    def field(self,where,key,name):
        z=(self.ft if where=='faces' else self.ct)[name]
        return read_field(self.sol[where],key,z['start'],z['stop'])
    def face(self,key,name):
        return self.field('faces',key,name)
    def cell(self,key,name):
        return self.field('cells',key,name)
    @property
    def nodes(self):
        if self._coords is None:
            src=self.m['nodes/coords']
            self._coords=np.concatenate([d[:] for d in sorted(src.values(),key=lambda d:int(d.attrs.get('minId',[1])[0]))])
            nn=self.m['faces/nodes/1/nnodes'][:].astype(np.int32)
            self.indptr=np.empty(len(nn)+1,dtype=np.int64)
            self.indptr[0]=0
            self.indptr[1:]=np.cumsum(nn)
            self.indices=self.m['faces/nodes/1/nodes'][:].astype(np.int32)-1
        return self._coords
    def surface(self,name):
        """Physical centroid, unsigned area and nodal connectivity in the actual CFF face order."""
        xyz=self.nodes
        z=self.ft[name]
        a,b=z['start'],z['stop']
        k=self.indptr[a:b+1]
        if k[0]==k[-1]:
            o=self.m['faces/interface/'+str(z['id'])]
            return o['centroid'][:],np.linalg.norm(o['area'][:],axis=1),None
        return self.surface_range(a,b)
    def surface_range(self,a,b):
        xyz=self.nodes
        ptr=self.indptr[a:b+1]
        n=np.diff(ptr)
        assert np.min(n)>=3
        ix=self.indices[ptr[0]:ptr[-1]]
        pts=xyz[ix]
        end=ptr[1:]-ptr[0]-1
        nx=np.arange(len(ix),dtype=np.int32)+1
        nx[end]-=n
        start=ptr[:-1]-ptr[0]
        ctr=np.add.reduceat(pts,start,axis=0)/n[:,None]
        vec=np.add.reduceat(np.cross(pts,pts[nx]),start,axis=0)/2.
        return ctr,np.linalg.norm(vec,axis=1),(n,ix)
    def vertex_centres(self):
        """Every vertex in a hex or wedge belongs to three faces. Ignore nonconformal children."""
        xyz=self.nodes
        nn=np.diff(self.indptr)
        c0=self.m['faces/c0/1'][:].astype(np.int32)-1
        c1=np.full(self.nf,-1,dtype=np.int32)
        for d in self.m['faces/c1'].values():
            off=int(d.attrs['minId'][0])-1
            c1[off:off+len(d)]=d[:].astype(np.int32)-1
        sums=np.zeros((self.nc,4),float)
        chunk=200000
        for a in range(0,self.nf,chunk):
            b=min(a+chunk,self.nf)
            ptr=self.indptr[a:b+1]
            nz=nn[a:b]>0
            if not nz.any():continue
            pts=xyz[self.indices[ptr[0]:ptr[-1]]]
            cum=np.add.reduceat(pts,ptr[:-1][nz]-ptr[0],axis=0)
            weights=np.column_stack([cum,nn[a:b][nz]])
            for own in (c0,c1):
                ids=own[a:b][nz]
                valid=ids>=0
                np.add.at(sums,ids[valid],weights[valid])
        assert np.isin(sums[:,3],[18.,24.]).all(),np.unique(sums[:,3],return_counts=True)
        return sums[:,:3]/sums[:,3,None]
    def face_values(self,name):
        ctr,area,conn=self.surface(name)
        out={'x':ctr,'A':area,'T':self.face('T',name),'Q':self.face('HEAT_FLUX',name)}
        if name.startswith(('inlet','outlet')):
            out.update(m=-self.face('FLUX',name),p=self.face('P',name))
        if name.startswith('pipe-') and not name.endswith('shadow'):
            out['shear']=self.face('WALL_SHEAR',name)
            if 'SV_WALL_YPLUS_UTAU' in self.sol['faces']:
                out['yp']=self.face('WALL_YPLUS_UTAU',name)
        return out

def ascii_data(path):
    import pandas as pd
    f=pd.read_csv(path,skipinitialspace=True)
    assert f['cell-id'].nunique()==len(f)
    return f

def align_mesh(pair,path,export):
    centres=pair.vertex_centres()
    print('native vertex centres',centres.shape,flush=True)
    md=np.load(path)
    verts=md['nodes']*.001
    blocks=sorted(k for k in md.keys() if k.startswith('conn'))
    sorted_centres=np.vstack([verts[md[name]].mean(axis=1) for name in blocks])
    assert len(centres)==len(sorted_centres)
    tree=cKDTree(centres)
    distance,perm=tree.query(sorted_centres)
    print('Native vs generator max coordinate error',distance.max(), 'nonunique',len(perm)-len(np.unique(perm)),flush=True)
    assert distance.max()<1.e-9 and np.unique(perm).size==len(perm)
    # Export and CFF can be renumbered independently by the parallel writer.
    pos=export[['x-coordinate','y-coordinate','z-coordinate']].to_numpy()
    dist,ids=tree.query(pos)
    count=len(ids)-len(np.unique(ids))
    print('Cell centroid to vertex mean max',dist.max(),'duplicates',count,flush=True)
    errors=np.zeros(1)
    if 'temperature' in export:
        temp=read_field(pair.sol['cells'],'T',0,pair.nc)
        errors=np.abs(export['temperature'].values-temp[ids])
    print('max T difference',errors.max(),'unmatched',np.sum(errors>6.e-8),flush=True)
    assert count==0 and errors.max()<6.e-8
    nt=np.empty(len(ids),np.int32)
    nt[ids]=np.arange(len(ids))
    # Confirm the full vector, pressure and thermal fields against independent native reads.
    err={'temperature':float(errors.max()),'mesh_m':float(distance.max()),'centroid_offset_m':float(dist.max())}
    for q,c in [('P','pressure'),('U','x-velocity'),('V','y-velocity'),('W','z-velocity')]:
        nf=pair.ct['coolant-c']['stop']
        native=read_field(pair.sol['cells'],q,0,nf)
        e=np.abs(native-export[c].to_numpy()[nt[:nf]])
        err[c]=float(e.max())
        assert e.max()<(5.1e-8 if q=='P' else 5.1e-10),(c,e.max())
    return perm,nt[perm],err

if __name__=='__main__':
    import sys
    p=Path(sys.argv[1]); mesh=Path(sys.argv[2])
    with Pair(p/'Channel3.cas.h5') as c:
        x=ascii_data(p/'fields.csv')
        pcm,pa,errs=align_mesh(c,mesh,x)
        print(errs)
        for name in ['pipe-a','inlet-a','outlet-a','cell-top']:
            f=c.face_values(name)
            print(name,f['A'].sum(),f['Q'].sum(),np.average(f['T'],weights=f.get('m',f['A'])))
            if 'yp' in f:print(np.average(f['yp'],weights=f['A']),f['yp'].max())
