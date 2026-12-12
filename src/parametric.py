"""Rebuild Channel 3 as independent OpenCASCADE solids. Coordinates and lengths are mm."""
from pathlib import Path
import argparse
import json
import math
import sys

import gmsh
import numpy as np
from geometry import BRANCHES, ROOT, DEPTH, L, W, H, R, R0, centreline

occ = gmsh.model.occ
OUT = ROOT / 'work' / 'rebuilt'
Z = -DEPTH / 2
TOL = 1e-8


def start():
    gmsh.initialize()
    gmsh.option.setNumber('General.Terminal', 0)
    gmsh.option.setNumber('General.NumThreads', 1)
    gmsh.option.setNumber('Geometry.OCCParallel', 0)


def volume(bodies):
    return math.fsum(occ.getMass(*it) for it in bodies if it[0] == 3)


def bodies():
    occ.synchronize()
    return gmsh.model.getEntities(3)


def export(path, named):
    tags = bodies()
    assert set(tags) == set(named), (tags, named)
    for body, name in named.items():
        gmsh.model.setEntityName(*body, name)
    gmsh.write(str(path))


def turn(cx, cy, quadrant, alternative):
    phi = quadrant * math.pi / 2
    if alternative:
        # Revolve a radial disc about the elbow axis, starting at a quadrant boundary.
        s, c = math.sin(phi), math.cos(phi)
        disk = occ.addDisk(cx+R*c, cy+R*s, Z, R0, R0, zAxis=[-s,c,0.], xAxis=[c,s,0.])
        solids = occ.revolve([(2, disk)],cx,cy,Z,0,0,1,math.pi/2)
        shape, = [it for it in solids if it[0] == 3]
    else:
        shape = 3, occ.addTorus(cx, cy, Z, R, R0, angle=math.pi/2)
        if quadrant:
            occ.rotate([shape], cx,cy,Z,0,0,1,phi)
    assert math.isclose(occ.getMass(*shape), .5*math.pi**2*R*R0**2, rel_tol=TOL)
    return shape


def pipe(branch, alternative):
    x, e, y = BRANCHES[branch]
    straight = [
        (x,W/2,x,y+R), (x+R,y,e-R,y), (e,y-R,e,R-y),
        (e-R,-y,x+R,-y), (x,-y-R,x,-W/2)
    ]
    elbows = [(x+R,y+R,2), (e-R,y-R,0), (e-R,R-y,3), (x+R,-y-R,1)]
    solids = []
    for j,(xa,ya,xb,yb) in enumerate(straight):
        if alternative:
            xa,ya,xb,yb = xb,yb,xa,ya
        solids.append((3,occ.addCylinder(xa,ya,Z,xb-xa,yb-ya,0.,R0)))
        if j<4:
            solids.append(turn(*elbows[j],alternative))
    fused,_ = occ.fuse(solids[:1], solids[1:])
    assert len(fused)==1
    length = centreline(branch)[2][-1]
    assert math.isclose(volume(fused), length*math.pi*R0**2, rel_tol=TOL)
    return fused[0]


def build(folder, positions, widths, alternative=False):
    name = 'revolved' if alternative else 'analytic'
    path = folder / name
    path.mkdir(exist_ok=True, parents=True)
    gmsh.model.add(name)
    pipes = {pipe(k, alternative): 'Liquid '+k.upper() for k in BRANCHES}
    vv = volume(pipes)
    assert len(bodies())==3
    # Place all models in the same physical coordinate system used in the paper.
    export(path/'Coolant.step', pipes)
    al = 3,occ.addBox(0., -W/2, -DEPTH, L, W, DEPTH)
    plate,_ = occ.cut([al], list(pipes))
    assert len(plate)==1
    assert math.isclose(volume(plate), L*W*DEPTH-vv, rel_tol=TOL)
    export(path/'Plate.step', {plate[0]:'Cold plate'})
    solids = {plate[0]:'Cold plate'}
    gap = dict(zip(positions,widths))
    start_x = (L-12*28.-sum(widths))/2
    x = start_x
    for j in range(1,13):
        cell = 3,occ.addBox(x,-74.,0.,28.,148.,H)
        solids[cell] = 'Cell '+str(j)
        x += 28.
        if j in gap:
            sheet = 3,occ.addBox(x,-74.,0.,gap[j],148.,H)
            solids[sheet] = 'Aluminium after cell '+str(j)
            x += gap[j]
    assert math.isclose(x,L-start_x,abs_tol=1e-8)
    export(path/'Module.step',solids)
    record=dict(positions=positions,widths=widths,axis_z=Z,margin=start_x,
                plate_volume=volume(plate),liquid_volume=vv,
                solids=len(solids),module_volume=volume(solids),sheet_mass_kg=sum(widths)*148.*H*2698e-9)
    gmsh.model.remove()
    return record


def import_solids(filename, original=False):
    imported = occ.importShapes(str(filename))
    assert all(d==3 for d,k in imported)
    if original:
        occ.rotate(imported, 0.,0.,0.,0.,0.,1.,math.pi)
        occ.translate(imported, 29.,0.,0.)
    occ.synchronize()
    return sorted(imported, key=lambda p: (round(occ.getCenterOfMass(*p)[2],3),
                     round(occ.getCenterOfMass(*p)[0],5),round(occ.getMass(*p),4)))


def compare(a,b,original=False):
    gmsh.model.add('overlap')
    left=import_solids(a)
    right=import_solids(b, original=original)
    assert len(left)==len(right)
    rows=[]
    for one,two in zip(left,right):
        v1=occ.getMass(*one)
        v2=occ.getMass(*two)
        a1=occ.getCenterOfMass(*one)
        a2=occ.getCenterOfMass(*two)
        common,_=occ.intersect([one],[two])
        vi=volume(common)
        tol=max(1e-6,1e-8*v1)
        mismatch=abs((v1-vi)+(v2-vi))
        distance=math.dist(a1,a2)
        assert abs(v1-v2)<tol and mismatch<tol and distance<1e-6,(v1,v2,vi,a1,a2,mismatch)
        rows.append(dict(volume_a=v1,volume_b=v2,common_mm3=vi,
                    abs_symmetric_difference_mm3=mismatch,centroid_gap_mm=distance))
    gmsh.model.remove()
    return rows


def plate_stl(step,folder,cut=False):
    # The original CAD-view renderer transforms from the input coordinate frame.
    # Preserve that renderer's convention for these two auxiliary meshes only.
    folder.mkdir(exist_ok=True,parents=True)
    gmsh.model.add('Plate section' if cut else 'Plate')
    (plate,)=import_solids(step)
    if cut:
        tool=3,occ.addBox(-10.,-100.,-7.5,400.,200.,70.)
        pieces,_=occ.cut([plate],[tool])
        (plate,)=pieces
    occ.rotate([plate],0.,0.,0.,0.,0.,1.,math.pi)
    occ.translate([plate],29.,0.,0.)
    occ.synchronize()
    gmsh.option.setNumber("Mesh.MeshSizeMax",4.)
    gmsh.option.setNumber("Mesh.MeshSizeMin",.4)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature",48)
    gmsh.model.mesh.generate(2)
    gmsh.option.setNumber("Mesh.Binary",1)
    target=folder/('open_plate.stl' if cut else 'plate.stl')
    gmsh.write(str(target))
    gmsh.model.remove()


def display_meshes():
    """Create the same two context surfaces in a fresh Gmsh session on every run."""
    start()
    try:
        for cut in (False,True):
            plate_stl(OUT/'reference/analytic/Plate.step', ROOT/'work/cad/display',cut)
    finally:
        gmsh.finalize()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tag',default='reference')
    parser.add_argument('--gaps',type=int,nargs='+',default=[])
    parser.add_argument('--mm',type=float,nargs='+',default=[])
    parser.add_argument('--stl',action='store_true')
    parser.add_argument('--original',action='store_true',help='Optional overlap with inputs/3.STEP for the reference only.')
    opts=parser.parse_args()
    positions=opts.gaps
    widths=opts.mm
    if len(widths)==1:widths*=len(positions)
    assert sorted(set(positions))==positions and all(1<=j<=11 for j in positions)
    assert len(widths)==len(positions) and all(v>0 for v in widths)
    assert sum(widths)<30. and opts.tag.replace('_','').isalnum()
    assert bool(positions)==(opts.tag!='reference')
    assert not opts.original or not positions
    dest=OUT/opts.tag
    start()
    try:
        a,b=[build(dest,positions,widths,alt) for alt in (False,True)]
        assert all(math.isclose(a[k],b[k],rel_tol=TOL) for k in ['plate_volume','liquid_volume','module_volume'])
        audit=dict(dimensions=a)
        for file in ['Module.step','Coolant.step','Plate.step']:
            audit[file]=compare(dest/'analytic'/file,dest/'revolved'/file)
        if opts.original:
            audit['original']=compare(dest/'analytic/Module.step',ROOT/'inputs/3.STEP',True)
        (dest/'comparison.json').write_text(json.dumps(audit,indent=2))
        for k,v in audit.items():
            if k!='dimensions':
                print(opts.tag,k,len(v),'solids, largest disagreement in mm3',
                      max(t['abs_symmetric_difference_mm3'] for t in v))
    finally:
        gmsh.finalize()
    if opts.stl:display_meshes()


if __name__=='__main__':main()
