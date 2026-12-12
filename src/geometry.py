"""Channel 3 reconstructed in mm. X = 29 - X_STEP, Y = -Y_STEP, Z = Z_STEP."""
from pathlib import Path
import math
import json
import numpy as np

# Position of left and right vertical runs and the half separation of the legs.
BRANCHES = {"a": (20.,300.,19.), "b": (40.,323.,39.), "c": (60.,343.,59.)}
R = 10.
R0 = 5.
L, W, H, DEPTH = 366., 158., 115., 15.
YMAX = W/2
ROOT = Path(__file__).resolve().parents[1]

def centreline(key, dx=2., nb=12, end=None):
    """Tabulate exact tangents and arc lengths, including four quarter turns."""
    x0, x1, half = BRANCHES[key]
    end = end or dx
    legs = [YMAX-half-R,x1-x0-2*R,2*(half-R),x1-x0-2*R,YMAX-half-R]
    th = -math.pi/2
    p0 = np.array([x0,YMAX])
    pos, vec, ss = [p0], [np.array([0.,-1.])], [0.]
    for j,l in enumerate(legs):
        # Closely spaced entry, exit and bend stations, relaxed on long straights.
        ds = min(dx, end * (1.2 if j in [0,2,4] else 2.))
        nn = max(2, int(math.ceil(l/ds)))
        u = np.linspace(0.,1.,nn+1)
        if j in (1,3):
            slope = end/ds
            z = u - (1-slope)*np.sin(2*math.pi*u)/(2*math.pi)
        else:
            z = u
        p0, s0, t = pos[-1], ss[-1], vec[-1]
        for d in z[1:] * l:
            pos.append(p0 + t*d)
            vec.append(t)
            ss.append(s0+d)
        if j == 4:
            break
        sign = [1,-1,-1,1][j]
        c = pos[-1] + sign*R*np.array([-t[1],t[0]])
        s0 = ss[-1]
        for angle in np.linspace(0.,math.pi/2,nb+1)[1:]:
            theta = th + sign*angle
            tangent = np.array([math.cos(theta),math.sin(theta)])
            pos.append(c + sign*R*np.array([tangent[1],-tangent[0]]))
            vec.append(tangent)
            ss.append(s0+R*angle)
        th += sign*math.pi/2
    assert np.allclose(pos[-1], [x0,-YMAX])
    assert abs(ss[-1] - sum(legs) - 2*math.pi*R)<1e-6
    return np.array(pos),np.array(vec),np.array(ss)

def cross_section(n, nr, ns, ratio):
    """Quadrilateral core, n cells per quadrant. Preserve analytical port area."""
    ang = np.pi/(2*n)
    rw = R0*np.sqrt(ang/np.sin(ang))
    core_grid = np.linspace(-1.,1.,n+1)
    u,v = np.meshgrid(core_grid,core_grid)
    core = np.stack([1.96*u*(1-.105*v*v),1.96*v*(1-.105*u*u)],-1)
    ids = np.arange((n+1)**2).reshape(n+1,n+1)
    border = np.r_[ids[0,:-1], ids[:-1,-1], ids[-1,:0:-1], ids[:0:-1,0]]
    coords = [core.reshape(-1,2)]
    quad = [np.stack([ids[:-1,:-1],ids[:-1,1:],ids[1:,1:],ids[1:,:-1]],-1).reshape(-1,4)]
    angles = -3*np.pi/4+ang*np.arange(4*n)
    wall = rw*np.stack([np.cos(angles),np.sin(angles)],1)
    square = 7.5*np.stack([u.ravel()[border],v.ravel()[border]],1)
    prev = border
    start = coords[0][border]
    wall_ids = None
    for j in range(1,nr+ns+1):
        if j<=nr:
            frac=(1-ratio**(-j))/(1-ratio**(-nr))
            pts = start + frac*(wall-start)
        else:
            pts=wall+(square-wall)*(j-nr)/ns
        cur = len(coords[0])+(j-1)*4*n+np.arange(4*n)
        if j == nr:
            wall_ids = cur.copy()
        coords.append(pts)
        quad.append(np.stack([prev,cur,np.roll(cur,-1),np.roll(prev,-1)],1))
        prev=cur
    coords=np.concatenate(coords)
    quad=np.concatenate(quad)
    nflu=n*n+nr*4*n
    p=coords[quad]
    a = .5*np.sum(p[:,:,0]*np.roll(p[:,:,1],-1,axis=1)-p[:,:,1]*np.roll(p[:,:,0],-1,axis=1),axis=1)
    assert np.min(a)>0
    assert np.isclose(a[:nflu].sum(),np.pi*R0*R0)
    if ns:assert np.isclose(a.sum(),225.)
    else:assert len(a)==nflu and np.isclose(a.sum(),np.pi*R0*R0)
    return coords,quad,nflu,wall_ids,prev

def audit_step(path=ROOT/'inputs'/'3.STEP'):
    import gmsh
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal",0)
    occ=gmsh.model.occ
    occ.importShapes(str(path))
    occ.synchronize()
    bodies=[]
    for dim,tag in gmsh.model.getEntities(3):
        box=np.array(occ.getBoundingBox(dim,tag)).round(5)
        bodies.append(dict(volume=occ.getMass(dim,tag),bounds=box.tolist()))
    torus=[]
    cyl=[]
    for dim,tag in gmsh.model.getEntities(2):
        kind=gmsh.model.getType(dim,tag)
        if kind in ('Torus','Cylinder'):
            pt=occ.getCenterOfMass(dim,tag)
            box=occ.getBoundingBox(dim,tag)
            (torus if kind=='Torus' else cyl).append(dict(center=pt,bounds=box,area=occ.getMass(dim,tag)))
    gmsh.finalize()
    bodies.sort(key=lambda b:b['bounds'][2])
    assert len(bodies)==13
    assert np.allclose(bodies[0]['bounds'],[-337,-79,-15,29,79,0],atol=0.0001)
    for i,body in enumerate(sorted(bodies[1:],key=lambda b:-b['bounds'][0])):
        assert np.allclose(body['bounds'],[-14-28*i,-74,0,14-28*i,74,115],atol=0.0001)
        assert abs(body['volume']-28*148*115)<0.0001
    lengths={k:centreline(k)[2][-1] for k in BRANCHES}
    v_cad=L*W*DEPTH-bodies[0]['volume']
    v_swept=np.pi*25*sum(lengths.values())
    assert np.isclose(v_cad,v_swept,rtol=1.e-6)
    print('STEP void and swept volume [mm3]',v_cad,v_swept,'lengths [mm]',lengths)
    print('Torus and cylinder face counts',len(torus),len(cyl))
    out=dict(solids=bodies,cylinders=cyl,torus=torus,branch_lengths_mm=lengths,void_mm3=v_cad,swept_mm3=v_swept)
    (ROOT/'results').mkdir(exist_ok=True)
    (ROOT/'results'/'cad_audit.json').write_text(json.dumps(out,indent=2))
    return out

if __name__=="__main__":
    audit_step()
