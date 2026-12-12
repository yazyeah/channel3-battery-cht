"""Integrate signed mass flux on every interior transverse face of the swept liquid grid.

The mapping through adjacent volumes is verified by the physical face centres
and the oriented polygon areas read from the native HDF5 pair.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import gc
from pathlib import Path
import sys
import numpy as np
from scipy.spatial import cKDTree
from cff import Pair
from geometry import BRANCHES
from audit import ROOT, readj, write, sha, table

OUT = ROOT / "results/normal"
RHO = 1073.55


def neighbour(m, a, b):
    other = np.full(b-a, -1, dtype=np.int64)
    for dataset in m["faces/c1"].values():
        start = int(dataset.attrs["minId"][0])-1
        lo, hi = max(a,start), min(b,start+len(dataset))
        if hi>lo:
            other[lo-a:hi-a] = dataset[lo-start:hi-start].astype(np.int64)-1
    assert other.min()>=0
    return other


def face_mapping(case, key, inv, offset, count, n, centre, tangent, section):
    name = "inside-coolant-"+key
    z = case.ft[name]
    a,b = z["start"],z["stop"]
    io = case.m["faces/c0/1"][a:b].astype(np.int64)-1
    it = neighbour(case.m,a,b)
    p = inv[io]-offset
    q = inv[it]-offset
    layer0 = p//n
    layer1 = q//n
    assert min(p.min(),q.min())>=0 and max(p.max(),q.max())<n*count
    change = np.flatnonzero(layer0!=layer1)
    assert len(change)==n*(count-1)
    assert np.all(abs(q[change]-p[change])==n)
    # Each face is on the cross-plane upstream of the following row of volumes.
    local = np.maximum(layer0[change],layer1[change])
    col = p[change]%n
    assert np.unique((local-1)*n+col).size==len(change)
    coeff = np.sign(q[change]-p[change])
    source = case.face("FLUX",name)
    mass = source[change]*coeff
    full = np.empty((count-1,n))
    full[local-1,col]=mass
    # Derive the sign by a different route. Fluent CFF face winding has
    # its positive area vector pointing towards the first neighbour.
    nodes = case.nodes
    indices = a+change
    assert (case.indptr[indices+1]-case.indptr[indices]==4).all()
    pts = nodes[case.indices[case.indptr[indices,None]+np.arange(4)]]
    vec = .5*np.cross(pts[:,2]-pts[:,0],pts[:,3]-pts[:,1])
    xyz = pts.mean(axis=1)*1.e3
    axis = tangent[local]
    positions = xyz[:,:2]-centre[local]
    normal = np.c_[-axis[:,1],axis[:,0]]
    distances = np.sum(positions*axis,axis=1)
    assert abs(distances).max()<1e-7
    uv = np.c_[np.sum(positions*normal,axis=1),xyz[:,2]+7.5]
    diff,other = cKDTree(section.mean(axis=1)).query(uv)
    assert diff.max() < 1e-7 and np.array_equal(col,other)
    projected = np.sum(vec[:,:2]*axis,axis=1)
    assert np.max(abs(abs(projected)-np.linalg.norm(vec,axis=1))) < 1e-14
    assert np.array_equal(-np.sign(projected),coeff)
    u = -source[change]/projected/RHO
    area2d = .5*np.sum(section[:,:,0]*np.roll(section[:,:,1],-1,axis=1)
                       -section[:,:,1]*np.roll(section[:,:,0],-1,axis=1),axis=1)*1e-6
    assert area2d.min()>0 and np.max(abs(area2d[col]-abs(projected)))<2.e-15
    assert abs(area2d.sum()-np.pi*.005**2)<1e-15
    normal_speed = full/(area2d[None,:]*RHO)
    assert np.max(abs(u-normal_speed[local-1,col])) < 1e-8
    # Sum each internal face into both adjoining cells. This check includes
    # the faces within a swept layer as well as those across the layer ends.
    net = np.bincount(p,weights=source,minlength=n*count)-np.bincount(q,weights=source,minlength=n*count)
    for port, end, sign in [("inlet-",0,-1),("outlet-",count-1,1)]:
        zone = case.ft[port+key]
        indices = case.m["faces/c0/1"][zone["start"]:zone["stop"]].astype(np.int64)-1
        flux = case.face("FLUX",port+key)
        assert np.all(sign*flux>0) and len(indices)==n
        target = inv[indices]-offset
        assert len(np.unique(target))==n and np.all(target//n==end)
        net[target]+=flux
    return full, area2d, net.reshape(count,n),normal_speed


def calculate(job):
    w = ROOT/"work"/job
    dest = OUT/job
    dest.mkdir(parents=True,exist_ok=True)
    cfg = readj(w/"config.json")
    assert not cfg.get("reverse") and not cfg.get("velocities")
    p = ROOT/"work/mesh"/cfg["mesh"]
    setting=readj(p.with_suffix(".json"))
    n=setting["nflu"]
    with np.load(w/"mapped.npz") as f:
        inv = np.argsort(f["source_id"])
        vel = f["vel"]
    with np.load(p.with_suffix(".npz")) as geom:
        section = geom["uv"][geom["quads"][:n]]
    offset=0
    metrics, dataset=[],dict(section=section)
    file="Flow.cas.h5" if cfg.get("isothermal") else "Channel3.cas.h5"
    with Pair(w/file) as case:
        assert len(inv)==case.nc
        for key in BRANCHES:
            prof=setting["profiles"][key]
            coord = np.asarray(prof["centre_mm"])
            axis = np.asarray(prof["tangent"])
            s = np.asarray(prof["stations_mm"])
            count = len(s)-1
            assert prof["pipe_hex"]==n*count
            m,area,imb,u=face_mapping(case,key,inv,offset,count,n,coord,axis,section)
            thru = m.sum(axis=1)
            neg = -np.minimum(m,0.).sum(axis=1)
            area_share = (m<0)@area/area.sum()
            outflow = neg/thru
            nominal = RHO*.128*np.pi*.005**2
            tol = np.max(abs(thru-nominal))/nominal
            assert tol < 1.e-6 and abs(imb).max()<1.e-9, (tol, abs(imb).max())
            # Opposing flow evaluated independently from the velocity vector in the two
            # neighbouring control volumes. This is an approximation to the face field.
            v = vel[offset:offset+n*count].reshape(count,n,3)
            us = .5*np.einsum("ijk,ik->ij",(v[1:,:,:2]+v[:-1,:,:2]),axis[1:-1])
            other = -np.minimum(us,0.)@area/(.128*area.sum())
            k = int(outflow.argmax())
            assert outflow[k]<.1 and outflow[k]>0
            assert abs(other[k]-outflow[k])<.003, (other[k],outflow[k])
            metric=dict(passage=key.upper(), between=count-1, transverse_faces=m.size,
                        relative_fluctuation=tol, worst_cell_kg_s=abs(imb).max(),
                        reverse_planes=int((neg>0).sum()), reversed_faces=int((m<0).sum()),
                        section=k+1,s_mm=s[k+1],x_mm=coord[k+1,0], y_mm=coord[k+1,1],
                        min_axial_m_s=u[k].min(), maximum_axial_m_s=u[k].max(),
                        reverse_mg_s=neg[k]*1.e6, fraction_pct=100*outflow[k],
                        area_pct=100*area_share[k], adjacent_pct=100*other[k])
            metrics.append(metric)
            table(dest/(key+".csv"),[dict(plane=j+1,s_mm=s[j+1],x_mm=coord[j+1,0],y_mm=coord[j+1,1],
                    net_kg_s=thru[j],reverse_kg_s=neg[j],fraction_pct=100*outflow[j],
                    area_pct=100*area_share[j],min_m_s=u[j].min(),max_m_s=u[j].max())
                    for j in range(count-1)])
            dataset.update({key+"_s":s[1:-1],key+"_centre":coord[1:-1],key+"_tangent":axis[1:-1],
                            key+"_speed":u,key+"_area":area,key+"_net":thru,key+"_reverse":neg})
            print(job,key,round(tol,14),round(outflow[k]*100,6),round(s[k+1],4),flush=True)
            offset+=n*count
    np.savez(dest/"planes.npz",**dataset)
    table(dest/"measurements.csv",metrics)
    return metrics


def paired(stem):
    x=calculate(stem+"_a")
    gc.collect()
    y=calculate(stem+"_b")
    assert x==y
    for file in ["a.csv","b.csv","c.csv","measurements.csv"]:
        assert sha(OUT/(stem+"_a")/file)==sha(OUT/(stem+"_b")/file)
    with np.load(OUT/(stem+"_a")/"planes.npz") as a,np.load(OUT/(stem+"_b")/"planes.npz") as b:
        assert a.files==b.files
        assert all(np.array_equal(a[k],b[k]) for k in a.files)
    write(OUT/(stem+".json"),x)
    gc.collect()


if __name__=="__main__":
    for case in sys.argv[1:]:
        paired(case)
