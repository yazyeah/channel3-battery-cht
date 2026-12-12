"""Resolve conduction in both materials using the contact temperature on the stack side.

The unknowns here stop at the top of the cooling plate. A discrete cosine
transform diagonalises the insulated part of the y operator. A preconditioned
conjugate gradient iteration then enforces both y-side film conditions, which
depend on the local material. All quantities in this module use SI units.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import gc
import csv
import sys
import numpy as np
from scipy import sparse
from scipy.fft import dct, idct
from scipy.sparse.linalg import LinearOperator, cg, splu
from scipy.spatial import cKDTree
from audit import ROOT, readj, write, table
from cff import Pair
from model import sheet_widths

OUT = ROOT / "results/conduction"


def stack_mesh(cfg):
    nx, ny, nz = readj(ROOT/"work/mesh"/(cfg["mesh"]+".json"))["settings"][-3:]
    sheet = sheet_widths(cfg.get("positions",[]), cfg.get("insert_width_mm",1.))
    width = []
    label = []
    for i in range(1,13):
        width += [.028/nx]*nx
        label += [i]*nx
        if i in sheet:
            width += [sheet[i]*.0005]*2
            label += [0,0]
    t = np.arange(nz+1)/nz
    z = .115*(t - .38*np.sin(2*np.pi*t)/(2*np.pi))
    x = np.cumsum(np.r_[0.,width])
    x += .183 - .5*x[-1]
    y = np.linspace(-.074,.074,ny+1)
    return (x,y,z),np.array(label)


def face_data(job, axes, labels):
    xe,ye,_ = axes
    x, y = (.5*(v[1:]+v[:-1]) for v in (xe,ye))
    c = np.array(np.meshgrid(x,y,[0.],indexing="ij")).reshape(3,-1).T
    area = np.outer(np.diff(xe),np.diff(ye))
    with Pair(ROOT/"work"/job/"Channel3.cas.h5") as pair:
        surfaces = ["cell-base"] + (["fin-foot-shadow"] if (labels==0).any() else [])
        patches = [pair.face_values(name) for name in surfaces]
        fields = {k:np.concatenate([f[k] for f in patches]) for k in ["x","T","Q","A"]}
        dist, index = cKDTree(fields["x"]).query(c)
        assert len(np.unique(index)) == len(fields["x"]) == len(c)
        assert dist.max() < 1.e-10
        assert np.max(abs(area.ravel()-fields["A"][index])) < 1e-13
        return (fields["T"][index].reshape(area.shape),
                -fields["Q"][index].reshape(area.shape))


def conduction(axes, label, base, q=24000., h=5., ambient=300.):
    dx, yd, dz = map(np.diff, axes)
    dy = yd[0]
    assert np.ptp(yd) < 1e-14
    nx, ny, nz = len(dx), len(yd), len(dz)
    kx = np.where(label,14.9,225.94)
    kz = np.where(label,.9,225.94)
    du = np.outer(dx,dz)
    n = nx*nz
    gx = dz[None,:] / (.5*(dx[1:]/kx[1:]+dx[:-1]/kx[:-1]))[:,None]
    gz = (dx*kz)[:,None]/(.5*(dz[1:]+dz[:-1]))[None,:]
    centre = np.zeros_like(du)
    centre[:-1] += gx
    centre[1:] += gx
    centre[:,:-1] += gz
    centre[:,1:] += gz
    centre[[0,-1]] += dz / (1/h + .5*dx[0]/kx[0])
    gfoot = 2*kz*dx/dz[0]
    centre[:,0] += gfoot
    centre[:,-1] += dx / (1/h + .5*dz[-1]/kz)
    across = np.column_stack([gz,np.zeros(nx)]).ravel()[:-1]
    mat = sparse.diags([-gx.ravel(),-across,centre.ravel(),-across,-gx.ravel()],
                       [-nz,-1,0,1,nz],shape=(n,n),format="csc")
    # Off-diagonal x and z entries pair exactly. Row sums equal boundary conductances.
    ky = (du*kx[:,None]/dy**2).ravel()
    edge = (du/(1/h+.5*dy/kx[:,None])/dy).ravel()
    rhs = np.repeat((du*q*(label[:,None]!=0))[:,:,None],ny,axis=2)
    rhs[:,0,:] += gfoot[:,None]*(base-ambient)
    def action(x):
        u = x.reshape(n,ny)
        v = mat@u
        flux = (u[:,1:]-u[:,:-1])*ky[:,None]
        v[:,1:] += flux
        v[:,:-1] -= flux
        v[:,0] += edge*u[:,0]
        v[:,-1] += edge*u[:,-1]
        return v.ravel()
    def precondition(x):
        a = dct(x.reshape(n,ny), norm="ortho", axis=1)
        for j,solve in enumerate(sol):
            a[:,j] = solve.solve(a[:,j])
        return idct(a,norm="ortho",axis=1).ravel()
    levels = 4*np.sin(.5*np.pi*np.arange(ny)/ny)**2
    sol = [splu(mat+sparse.diags(ky*factor,format="csc")) for factor in levels]
    shape = (n*ny,n*ny)
    op = LinearOperator(shape, matvec=action, dtype=np.float64)
    m = LinearOperator(shape, matvec=precondition, dtype=np.float64)
    result, info = cg(op, rhs.ravel(), M=m, rtol=2e-14, atol=1e-14, maxiter=75)
    assert info==0, info
    actual_residual = abs(action(result)-rhs.ravel()).max()*dy
    full = result.reshape(nx,nz,ny).transpose(0,2,1) + ambient
    heat = (full[:,:,0]-base)*dy*gfoot[:,None]
    return full, heat, actual_residual


def analyse(job):
    work=ROOT/"work"/job
    cfg=readj(work/"config.json")
    assert not any(k in cfg for k in ("kz","h_top","h_other"))
    report=readj(ROOT/"results"/job/"summary.json")
    axes,material=stack_mesh(cfg)
    base,original=face_data(job,axes,material)
    temp,heat,residual=conduction(axes,material,base,q=cfg.get("q",24000.),h=cfg.get("h",5.),ambient=cfg.get("ambient",300.))
    i,j,k=temp.shape
    xyz=np.array(np.meshgrid(*(.5*(a[:-1]+a[1:]) for a in axes),indexing="ij")).reshape(3,-1).T
    with np.load(work/"mapped.npz") as f:
        z=f["zone"]
        hit=(z==5)|(z==7)
        coordinates=f["xyz"][hit]*.001
        d,order=cKDTree(coordinates).query(xyz)
        assert np.unique(order).size == len(coordinates) == i*j*k and d.max()<1.e-8
        based=f["T"][hit][order].reshape(i,j,k)
    peak=temp[material>0].max()
    stats=dict(volumes=temp.size, base_faces=base.size, peak_K=peak,
               peak_difference_K=peak-report["t_peak"], max_abs_K=abs(temp-based).max(),
               rms_K=np.sqrt(np.mean((temp-based)**2)), base_W=heat.sum(),
               base_difference_W=heat.sum()-report["qcontact"], max_face_W=abs(heat-original).max(),
               residual_W=residual)
    print(job, stats, flush=True)
    assert stats["max_abs_K"] < 1e-6
    assert stats["max_face_W"] < 1e-7 and abs(stats["base_difference_W"]) < 1e-6
    assert residual<1e-9
    dest = OUT / (job + "_base.csv")
    x, y = (.5*(a[1:]+a[:-1]) for a in axes[:2])
    table(dest,[dict(x_mm=x[ci]*1000,y_mm=y[cj]*1000,cell=material[ci],
                     base_K=base[ci,cj],to_plate_W=original[ci,cj])
                for ci in range(i) for cj in range(j)])
    write(OUT/(job+".json"), stats)
    return stats


def check(stem):
    OUT.mkdir(exist_ok=True,parents=True)
    a=analyse(stem+"_a")
    gc.collect()
    b=analyse(stem+"_b")
    gc.collect()
    assert a==b


def released():
    # The published geometry and thermal contact faces supply all data needed
    # by this independent solid-domain calculation. No case file is read.
    import gzip
    cubes=np.frombuffer(gzip.decompress((ROOT/"docs/fields/stacks.pack").read_bytes()),dtype="<f8")
    data=ROOT/"data/design"
    sets=readj(ROOT/"viewer/variants.json")
    reports=list(csv.DictReader((data/"solutions.csv").read_text(encoding="utf-8").splitlines()))
    for config,record in zip(sets,reports,strict=True):
        name=record["study"]
        boundary=np.genfromtxt(data/"boundary"/(name+".csv"),names=True,delimiter=",")
        label=np.asarray(config["owner"])
        xe=np.asarray(config["edges"])*.001
        ze=np.asarray(config["z"])*.001
        nx=len(xe)-1
        ny=len(boundary)//nx
        ye=np.linspace(-.074,.074,ny+1)
        assert ny%2==0 and len(boundary)==nx*ny
        assert np.allclose(boundary["x_mm"],np.repeat(500*(xe[1:]+xe[:-1]),ny),rtol=0,atol=1e-7)
        assert np.allclose(boundary["y_mm"],np.tile(500*(ye[1:]+ye[:-1]),nx),rtol=0,atol=1e-7)
        assert np.array_equal(boundary["cell"],np.repeat(label,ny))
        base=boundary["base_K"].reshape(nx, ny)
        T,Q,err=conduction((xe,ye,ze), label, base)
        assert err<1e-9 and abs(Q.ravel()-boundary["to_plate_W"]).max()<1e-7
        assert abs(Q.sum()-config["contact"])<1e-6
        assert abs(T[label!=0].max()-config["peak"])<1e-6
        assert abs(500*(ye[ny//2-1]+ye[ny//2])-config["y"])<1e-7
        delta=abs(T[:,ny//2-1,:].ravel()-config["T"]).max()
        assert delta<1e-6 and name==config['study'] and ny==config['layers']
        start=config['offset']
        snapshot=cubes[start:start+T.size].reshape(ny,nx,-1).transpose(1,0,2)
        delta=np.max(abs(T-snapshot))
        assert delta<1e-6
        volumes=np.einsum("i,j,k->ijk",np.diff(xe),np.diff(ye),np.diff(ze))
        means=[np.average(T[label==j],weights=volumes[label==j]) for j in range(1,13)]
        assert max(abs(np.array(means)-config["means"])) < 1e-6
        cells=list(csv.DictReader((data/"cells"/(name+".csv")).read_text(encoding="utf-8").splitlines()))
        for j,cell in enumerate(cells,1):
            assert abs(T[label==j].max()-float(cell["T_max"]))<1e-6
            assert abs(T[label==j].min()-float(cell["T_min"]))<1e-6
            assert abs(Q[label==j].sum()-float(cell["Q_bottom"]))<1e-6
        print(name, T.size, "solid volumes. Peak %.6f K. Full-field error %.3g K."%(T[label!=0].max(),delta))


if __name__=="__main__":
    if "--released" in sys.argv:
        released()
    else:
        for name in sys.argv[1:]:
            check(name)
