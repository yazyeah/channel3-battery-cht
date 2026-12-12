"""Deterministic swept hexagonal O-grid and extruded constrained triangles, Fluent ASCII."""
from pathlib import Path
import argparse, json, time
import numpy as np
import triangle
from geometry import BRANCHES, ROOT, L,W,H,DEPTH, YMAX, centreline, cross_section

# n per quadrant, coolant layers, aluminium layers, normal growth,
# straight pitch, quarter-bend divisions, end pitch, cell nx per module, ny, nz
LEVELS = {
    "pilot":(4,4,2,1.54,6.,5,3.,2,10,12),
    "coarse":(5,7,2,1.58,3.5,8,1.78,4,20,24),
    "medium":(7,9,3,1.415,2.45,12,1.25,5,28,34),
    "fine":(9,11,4,1.35,1.95,16,1.,6,34,44),
}
CAP = 0.70  # mm of the original plate. Put the mesh join entirely inside the aluminium.

def tube(key,uv,quads,nflu,outer,n,ds,nb,end):
    pos,tan,station=centreline(key,ds,nb,end)
    cross=np.stack([-tan[:,1],tan[:,0]],axis=-1)
    xy=pos[:,None,:]+uv[None,:,0:1]*cross[:,None,:]
    xyz=np.empty((*xy.shape[:2],3))
    xyz[:,:,:2]=xy
    xyz[:,:,2]=uv[None,:,1]-7.5
    ns=len(pos)-1
    conn=np.arange(xyz.shape[0]*xyz.shape[1],dtype=np.int32).reshape(xyz.shape[:2])
    bricks=np.concatenate((conn[:-1,quads],conn[1:,quads]),axis=2)
    outer_strip=conn[:,outer]
    # both vertical sides follow increasing z
    left=outer_strip[:,np.arange(4*n,3*n-1,-1)%(4*n)]
    right=outer_strip[:,n:2*n+1]
    info=dict(steps=ns,pipe_hex=ns*nflu,stations_mm=station.tolist(),centre_mm=pos.tolist(),tangent=tan.tolist())
    return xyz.reshape(-1,3),bricks[:,:nflu].reshape(-1,8),bricks[:,nflu:].reshape(-1,8),left,right,info

def fill_plate(xyz,sides,offset,n,dx):
    """Join vertical sides one-to-one. Triangles fill only the aluminium between sweeps."""
    vertices=[]
    segments=[]
    he=[]  # existing columns in plate
    def sidechain(s):
        idx=len(vertices)
        for row in s:
            assert np.allclose(xyz[row,2],np.linspace(-15,-CAP,n+1))
            vertices.append(xyz[row[0],:2].tolist())
            he.append(row)
        segments.extend([[j,j+1] for j in range(idx,len(vertices)-1)])
        return idx,len(vertices)-1
    def line(a,b):
        p=np.array(vertices[a])
        q=np.array(vertices[b])
        nn=max(1,int(np.ceil(np.linalg.norm(p-q)/dx)))
        node=a
        for point in np.linspace(p,q,nn+1)[1:-1]:
            segments.append([node,len(vertices)])
            node=len(vertices)
            vertices.append(point.tolist())
        segments.append([node,b])
    rim=[sidechain(s) for s in sides]
    idx=len(vertices)
    vertices.extend([[0,YMAX],[0,-YMAX],[L,YMAX],[L,-YMAX]])
    rim=[(idx,idx+1)]+rim+[(idx+2,idx+3)]
    for i in (0,2,4,6):
        for j in (0,1):
            line(rim[i][j],rim[i+1][j])
    line(*rim[0])
    line(*rim[-1])
    tri=triangle.triangulate(dict(vertices=vertices,segments=segments),f'pq28a{0.65*dx*dx:.5f}YQ')
    xy=tri['vertices']
    assert np.allclose(xy[:len(vertices)],vertices)
    ts=tri['triangles']
    mind=1.e6
    for k in range(3):
        u=xy[ts[:,(k+1)%3]]-xy[ts[:,k]]
        v=xy[ts[:,(k+2)%3]]-xy[ts[:,k]]
        ang=np.arccos(np.clip(np.einsum('ij,ij->i',u,v)/(np.linalg.norm(u,axis=1)*np.linalg.norm(v,axis=1)),-1,1))
        mind=min(mind,np.rad2deg(ang).min())
    extra=xy[len(he):]
    col=np.zeros((len(extra),n+1,3))
    col[:,:,:2]=extra[:,None]
    col[:,:,2]=np.linspace(-15.,-CAP,n+1)
    ids=np.arange(len(extra)*(n+1),dtype=np.int32).reshape(-1,n+1)+offset
    nd=np.vstack([np.asarray(he,dtype=np.int32),ids])
    prism=np.concatenate([nd[ts,:-1].transpose(0,2,1),nd[ts,1:].transpose(0,2,1)],axis=2)
    print('Aluminium triangulation',len(ts),'minimum angle',mind)
    return col.reshape(-1,3),prism.reshape(-1,6),mind

def pack(nx,ny,nz,offset,positions=(),thick=1.):
    """Keep all twelve heat-generating cells intact, including for the optional insert study."""
    from model import sheet_widths
    widths=sheet_widths(positions,thick)
    edge=15.-.5*sum(widths.values())
    x=np.linspace(15.,351.,12*nx+1)
    insert=np.zeros(len(x)-1,bool)
    if positions:
        axis=[edge]
        mask=[]
        for j in range(1,13):
            axis.extend(np.linspace(axis[-1],axis[-1]+28.,nx+1)[1:])
            mask.extend([False]*nx)
            if j in positions:
                axis.extend(np.linspace(axis[-1],axis[-1]+widths[j],3)[1:])
                mask.extend([True,True])
        x=np.array(axis)
        insert=np.array(mask)
        assert np.isclose(x[-1],366.-edge) and edge>0.
    y=np.linspace(-74.,74.,ny+1)
    # Controlled clustering at both the cooling face and the convecting top.
    h=np.linspace(0,1,nz+1)
    z=H*(h-0.38*np.sin(2*np.pi*h)/(2*np.pi))
    vertices=np.stack(np.meshgrid(z,y,x,indexing='ij'),axis=-1)[:,:,:,::-1].reshape(-1,3)
    ids=np.arange(len(vertices),dtype=np.int32).reshape(len(z),len(y),len(x))+offset
    corners=np.stack([ids[:,:-1,:-1],ids[:,:-1,1:],ids[:,1:,1:],ids[:,1:,:-1]],-1)
    all_hex=np.concatenate([corners[:-1],corners[1:]],axis=3)
    cells=all_hex[:,:,~insert].reshape(-1,8)
    fins=all_hex[:,:,insert].reshape(-1,8)
    # Conformal upper plate layer. The module and exposed rim are disjoint zones.
    margin=max(2,round(edge/(28./nx)))
    cap_x=np.r_[np.linspace(0,edge,margin+1)[:-1],x,np.linspace(366.-edge,366.,margin+1)[1:]]
    cap_y=np.r_[-79.,y,79.]
    skin=np.stack(np.meshgrid([-CAP,0.],cap_y,cap_x,indexing='ij'),axis=-1)[:,:,:,::-1]
    cap_ids=np.full(skin.shape[:3],-1,dtype=np.int32)
    cap_ids[1,1:-1,margin:-margin]=ids[0]
    new=cap_ids<0
    cap_ids[new]=np.arange(new.sum(),dtype=np.int32)+offset+len(vertices)
    cap_corner=np.stack([cap_ids[:,:-1,:-1],cap_ids[:,:-1,1:],cap_ids[:,1:,1:],cap_ids[:,1:,:-1]],-1)
    caps=np.concatenate([cap_corner[0],cap_corner[1]],axis=2).reshape(-1,8)
    return np.vstack([vertices,skin[new]]),cells,caps,fins

# Cyclic node ordering gives a right-hand normal pointing into the first cell.
HEX_Q=[[0,1,2,3],[4,7,6,5],[0,4,5,1],[1,5,6,2],[2,6,7,3],[3,7,4,0]]
WEDGE_Q=[[0,3,4,1],[1,4,5,2],[2,5,3,0]]
WEDGE_T=[[0,1,2],[3,5,4]]
NAMES={1:'coolant-a',2:'coolant-b',3:'coolant-c',4:'aluminium',5:'cells',6:'cap'}
BCS={2:'interior',3:'wall',5:'pressure-outlet',10:'velocity-inlet',24:'interface'}

def face_groups(xyz,blocks,num_cells,k,edge):
    """Pair exactly coincident faces. Each node ID is zero based until serialisation."""
    maps=(HEX_Q,WEDGE_Q) if k==4 else ([],WEDGE_T)
    data=[]
    zn=np.zeros(num_cells+1,dtype=np.int32)
    off=1
    for name,conn in blocks:
        local=maps[0 if conn.shape[1]==8 else 1]
        zn[off:off+len(conn)]=name
        for pattern in local:
            mat=np.empty((len(conn),k+1),dtype=np.int32)
            mat[:,:k]=conn[:,pattern]
            mat[:,k]=np.arange(off,off+len(conn))
            data.append(mat)
        off+=len(conn)
    if not data:return
    faces=np.concatenate(data)
    del data
    sorted_nodes=np.sort(faces[:,:k],axis=1)
    key=sorted_nodes[:,0].astype(np.uint64)
    for j in range(1,k):
        key*=np.uint64(15485863)
        key+=sorted_nodes[:,j].astype(np.uint64)
    ix=np.argsort(key)
    eq=key[ix[1:]]==key[ix[:-1]]
    assert not np.any(eq[:-1]&eq[1:]),'non-manifold'
    ai=ix[:-1][eq]
    bi=ix[1:][eq]
    assert np.array_equal(sorted_nodes[ai],sorted_nodes[bi]),'face hash collision'
    del sorted_nodes,ix,key,eq
    boundary=np.ones(len(faces),bool)
    boundary[ai]=False
    boundary[bi]=False
    c0=faces[ai,k]
    c1=faces[bi,k]
    z0,z1=zn[c0],zn[c1]
    replace=z0>z1
    ai[replace]=bi[replace]
    c0[replace],c1[replace]=c1[replace],c0[replace]
    z0[replace],z1[replace]=z1[replace],z0[replace]
    for b in np.unique(z0*10+z1):
        i,j=divmod(int(b),10)
        take=z0*10+z1==b
        if i==j:
            name='inside-'+NAMES[i]
            bc=2
        elif (i,j)==(5,6):
            name='cell-base'
            bc=3
        elif (i,j)==(5,7):
            name='cell-fin'
            bc=3
        elif (i,j)==(6,7):
            name='fin-foot'
            bc=3
        else:
            assert j==4 and i<4
            name='pipe-'+NAMES[i][-1]
            bc=3
        yield name,bc,np.column_stack([faces[ai[take],:k]+1,c0[take],c1[take]])
    del c0,c1,ai,bi,z0,z1
    f=faces[boundary]
    del faces
    cent=xyz[f[:,:k]].mean(1)
    x,y,z=cent.T
    zone=zn[f[:,k]]
    marked=np.zeros(len(zone),bool)
    def use(m):
        assert not np.any(marked&m)
        marked[m]=True
        return np.column_stack([f[m,:k]+1,f[m,k],np.zeros(np.sum(m),dtype=np.int32)])
    for i in [1,2,3]:
        for side, name, bc in [(1,'inlet-',10),(-1,'outlet-',5)]:
            m=(zone==i)&np.isclose(y,side*YMAX,atol=1e-7,rtol=0.)
            if m.any():
                yield name+NAMES[i][-1],bc,use(m)
    if edge is None:
        for i in (1,2,3):
            m=(zone==i)&(~marked)
            if m.any():yield 'pipe-'+NAMES[i][-1],3,use(m)
        assert marked.all()
        return
    at=lambda a,target: np.isclose(a,target,atol=1e-7,rtol=0.)
    ext=(at(x,0.)|at(x,L)|at(abs(y),YMAX))
    for name,m in [('deck',(zone==4)&at(z,-CAP)),('bottom',(zone==4)&at(z,-15.)),
                   ('plate-edge',(zone==4)&ext),('foot',(zone==6)&at(z,-CAP)),
                   ('lip',(zone==6)&at(z,0.)),('cap-edge',(zone==6)&ext),
                   ('cell-top',(zone==5)&at(z,115.)),('cell-end',(zone==5)&(at(x,edge)|at(x,L-edge))),
                   ('fin-top',(zone==7)&at(z,115.)),('fin-flank',(zone==7)&at(abs(y),74.)),
                   ('cell-flank',(zone==5)&at(abs(y),74.))]:
        if m.any():
            yield name,3,use(m)
    if not marked.all():
        print('Unclassified faces',np.sum(~marked),cent[~marked][:15])
        raise RuntimeError('open or disconnected cells')

def write_msh(out,xyz,blocks,edge):
    import tempfile
    nc=sum(len(c) for _,c in blocks)
    nn=len(xyz)
    info=dict(nodes=nn,cells=nc,zones={})
    print('nodes/cells',nn,nc,flush=True)
    assert max(nn,nc)<=1048576
    start=1
    zspec=[]
    with out.open('w',encoding='ascii',newline='\n') as file:
        w=file.write
        w('(0 "Channel 3 - SI units, O-grids and swept solids")\n(2 3)\n')
        w(f'(10 (0 1 {nn:x} 0 3))\n(10 (1 1 {nn:x} 1 3)(\n')
        np.savetxt(file,xyz*1.e-3,fmt='%.13g')
        w('))\n')
        w(f'(12 (0 1 {nc:x} 0))\n')
        for i,name in NAMES.items():
            group=[c for j,c in blocks if j==i]
            if not group:continue
            count=sum(len(c) for c in group)
            zone_type=1 if i<=3 else 17
            cell_type=4 if len(group)==1 else 0
            w(f'(12 ({i:x} {start:x} {start+count-1:x} {zone_type:x} {cell_type:x})')
            if cell_type==0:
                w('(\n')
                for c in group:
                    t='4' if c.shape[1]==8 else '6'
                    w(((' '.join([t]*40)+'\n')*(len(c)//40))+' '.join([t]*(len(c)%40))+'\n')
                w(')')
            w(')\n')
            zspec.append((i,'fluid' if i<=3 else 'solid',name))
            info['zones'][name]=dict(id=i,count=count,first=start,type=zspec[-1][1])
            start+=count
        # Combine mixed (triangular and quadrilateral) caps with identical labels.
        items={}
        for k in [3,4]:
            for name,bc,arr in face_groups(xyz,blocks,nc,k,edge):
                items.setdefault((name,bc),[]).append(arr)
        nf=sum(len(arr) for arrs in items.values() for arr in arrs)
        info['faces']=nf
        w(f'(13 (0 1 {nf:x} 0))\n')
        first=1
        for i,((name,bc),arrs) in enumerate(items.items(),11):
            count=sum(len(b) for b in arrs)
            mode=arrs[0].shape[1]-2 if len(arrs)==1 else 0
            w(f'(13 ({i:x} {first:x} {first+count-1:x} {bc:x} {mode:x})(\n')
            for data in arrs:
                fmt=('' if mode else str(data.shape[1]-2)+' ')+' '.join(['%x']*data.shape[1])+'\n'
                for lo in range(0,len(data),10000):
                    buf=data[lo:lo+10000].tolist()
                    w(''.join(fmt%tuple(r) for r in buf))
            w('))\n')
            zspec.append((i,BCS[bc],name))
            info['zones'][name]=dict(id=i,count=count,first=first,type=BCS[bc])
            first+=count
        for zid,kind,name in zspec:
            w(f'(45 ({zid} {kind} {name})())\n')
    return info

def main(level,positions=(),thick=1.,tag=''):
    t=time.time()
    n,nr,ns,r,ds,nb,end,nx,ny,nz=LEVELS[level]
    uv,quad,nflu,wall,outer=cross_section(n,nr,ns,r)
    for j in range(1,ns+1):
        uv[wall+4*n*j,1]-=(uv[outer,1]+7.5)*(CAP/15.)*j/ns
    fluids=[]
    shells=[]
    vertices=[]
    sides=[]
    offset=0
    profile={}
    for key in BRANCHES:
        xyz,fluid,solid,ls,rs,info=tube(key,uv,quad,nflu,outer,n,ds,nb,end)
        vertices.append(xyz)
        fluids.append(fluid+offset)
        shells.append(solid+offset)
        sides.extend([ls+offset,rs+offset])
        offset+=len(xyz)
        profile[key]=info
    vtx=np.concatenate(vertices)
    extra,prisms,minangle=fill_plate(vtx,sides,offset,n,ds*1.8)
    offset+=len(extra)
    cells,bricks,caps,fin=pack(nx,ny,nz,offset,positions,thick)
    xyz=np.vstack([vtx,extra,cells])
    blocks=[(i+1,part) for i,part in enumerate(fluids)]+[(4,np.vstack(shells)),(4,prisms),(5,bricks),(6,caps)]
    if positions:
        assert tag and len(set(positions))==len(positions) and all(0<i<12 for i in positions)
        NAMES[7]='spreaders'
        blocks.append((7,fin))
    else:
        NAMES.pop(7,None)
    level+=tag
    output=ROOT/'work'/'mesh'
    output.mkdir(parents=True,exist_ok=True)
    out=output/(level+'.msh')
    print('grid',level,'nflu per section',nflu,'radial layers',nr,'axial stations',[p['steps'] for p in profile.values()])
    print('bricks and prisms',[(zone,len(conn)) for zone,conn in blocks])
    from model import sheet_widths
    info=write_msh(out,xyz,blocks,15.-.5*sum(sheet_widths(positions,thick).values()))
    info.update(name=level,settings=LEVELS[level[:-len(tag)] if tag else level],profiles=profile,nflu=nflu,minimum_triangle_angle=float(minangle),cap_mm=CAP,
                positions=list(positions),insert_width_mm=thick if positions else 0.)
    info.update(first_layer_range_mm=[float(op(np.linalg.norm(uv[wall]-uv[wall-4*n],axis=1))) for op in (np.min,np.max)])
    (output/(level+'.json')).write_text(json.dumps(info,indent=2))
    np.savez(output/(level+'.npz'),nodes=xyz,**{f'conn{i}':c for i,(_,c) in enumerate(blocks)},uv=uv,quads=quad)
    print(out,'elapsed',round(time.time()-t,1),flush=True)
    return info

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument("level",nargs='+',choices=LEVELS)
    for name in parser.parse_args().level:
        main(name)
