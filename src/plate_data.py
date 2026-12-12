"""A compact, lossless connectivity description of the reference conjugate plate.

Temperature order is coolant A, B, C, collar bricks, triangular prisms and the
conformal aluminium cap. The twelve cells occupy their own atlas dataset.
"""
import numpy as np


def geometry(d, branches, add):
    m=d.mesh
    xyz=m['nodes']
    info=d.info
    uv=m['uv']
    quads=m['quads']
    assert len(uv)==640 and len(quads)==621
    # In the triangulated part each triangular column has nine prisms.
    conn=m['conn4'].reshape(-1,info['settings'][0],6)
    cols=xyz[conn[:,0,:3],:2]
    levels=np.r_[xyz[conn[0,:,0],2],xyz[conn[0,-1,3],2]]
    assert np.max(abs(xyz[conn[:,:,:3],:2]-cols[:,None]))<1e-10
    assert np.max(abs(xyz[conn[:,:,:3],2]-levels[None,:-1,None]))<1e-10
    assert np.max(abs(xyz[conn[:,:,3:],2]-levels[None,1:,None]))<1e-10
    assert np.max(abs(xyz[conn[:,:,3:],:2]-cols[:,None]))<1e-10
    cap=m['conn6']
    axes=[np.unique(xyz[cap.ravel(),j]) for j in range(3)]
    assert np.prod([len(ax)-1 for ax in axes])==len(cap)
    add('prisms',cols)
    metal=d.T[np.isin(d.data['zone'],[4,6])]
    assert len(metal)==len(m['conn3'])+len(m['conn4'])+len(cap)
    assert abs(metal.min()-d.stats['t_pla_min'])<1.e-10
    assert abs(metal.max()-d.stats['t_pla_max'])<1.e-10
    assert np.all((metal-293.15)+293.15==metal)
    add('metal',metal-293.15)
    endpoints=[]
    for k in branches:
        w=info['profiles'][k]
        endpoints.append([[w['stations_mm'][j],*w['centre_mm'][j],*w['tangent'][j]] for j in [0,-1]])
    return dict(levels=levels.tolist(),uv=uv.tolist(),quads=quads.tolist(),
                cap=[ax.tolist() for ax in axes],terminals=endpoints,
                counts=[len(m['conn'+str(k)]) for k in (0,1,2,3,4,6)])
