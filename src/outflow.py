"""Bore outlet first moments, kinetic energy factors and the mechanical energy change."""
from pathlib import Path
import csv,sys,math
import numpy as np
from audit import ROOT,readj,table,write
from cff import Pair
from geometry import BRANCHES
rho=1073.55

def centres(p,key,route):
    _,A,(n,ix)=p.surface(key)
    assert np.all(n==4)
    corners=p.nodes[ix].reshape(-1,4,3)[:,:,[0,2]]
    centre=corners.mean(axis=1)
    r=corners-centre[:,None,:]
    x,z=r.transpose(2,0,1)
    cross=x*np.roll(z,-1,axis=1)-z*np.roll(x,-1,axis=1)
    assert np.all(abs(np.abs(cross.sum(1))*.5-A)<2.e-15)
    if route=='a':
        c=centre+np.sum(cross[:,:,None]*(r+np.roll(r,-1,axis=1)),axis=1)/(3.*cross.sum(1)[:,None])
    else:
        v1,v2=r[:,1]-r[:,0],r[:,2]-r[:,0]
        a=.5*abs(v1[:,0]*v2[:,1]-v2[:,0]*v1[:,1])
        v3=r[:,3]-r[:,0]
        b=.5*abs(v2[:,0]*v3[:,1]-v3[:,0]*v2[:,1])
        assert np.max(abs((a+b)-A))<1.e-14
        p1=corners[:,[0,1,2]].mean(axis=1)
        p2=corners[:,[0,2,3]].mean(axis=1)
        c=(p1*a[:,None]+p2*b[:,None])/(a+b)[:,None]
    return c,A

def evaluate(run,route='a'):
    # Apply both integration routes to both complete fields. Route a uses the
    # saved mass flux. Route b uses the local normal velocity and face area.
    assert route in ('a','b')
    base=ROOT/'work'/run
    cfg=readj(base/'config.json')
    folder=ROOT/'results'/run
    data=readj(base/'metrics.json')
    values=list(csv.DictReader((folder/'branches.csv').read_text().splitlines()))
    rows=[]
    with Pair(base/'Channel3.cas.h5') as p:
        for i,k in enumerate(BRANCHES):
            name=data['outlets'][i]
            ref=np.array([BRANCHES[k][0],-7.5])
            x,A=centres(p,name,route)
            r=x*1000.-ref
            mass=-p.face_values(name)['m']
            u=np.stack([p.face(t,name) for t in 'UVW'],axis=1)
            normal=np.sign(p.surface(name)[0][:,1])*u[:,1]
            assert np.all(normal>0.) and np.max(abs(normal*rho*A-mass))<1.e-12
            if route=='b':mass=normal*rho*A
            ub=mass.sum()/(A.sum()*rho)
            U=float(values[i]['Uin'])
            assert abs(ub-U)<1.e-8
            centre=np.average(r,axis=0,weights=mass)
            c2=(u**2).sum(axis=1)
            if route=='a':alpha=np.average(c2,weights=mass)/U**2
            else:alpha=(A*normal*c2).sum()/(A.sum()*U**3)
            assert np.max(abs(np.average(r,weights=A,axis=0)))<1.e-8
            kin=.5*rho*U**2*(alpha-1.)
            dp=float(values[i]['pdrop'])
            total=float(values[i]['face_total_drop'])
            assert abs(dp-kin-total)<2.e-6
            rows.append(dict(branch=k.upper(),dx_mm=centre[0],dz_mm=centre[1],alpha=alpha,
                         delta_k_Pa=kin,p0_drop_Pa=total,loss_coefficient=2*total/(rho*U**2)))
    table(folder/('outflow_moments.csv' if route=='a' else 'outflow_triangle.csv'),rows)
    return rows
def paired(stem):
    a,b=[evaluate(stem+'_'+letter,'a') for letter in 'ab']
    x,y=[evaluate(stem+'_'+letter,'b') for letter in 'ab']
    assert a==b and x==y
    print(stem,'Both quadratures repeat exactly on independent fields')
    differences=[]
    for va,vb in zip(a,y):
        for k in va:
            if k=='branch':continue
            differences.append(dict(branch=va['branch'],metric=k,first=va[k],second=vb[k],difference=abs(va[k]-vb[k])))
    table(ROOT/'results/paired'/stem/'outflow_moments.csv',differences)
    error=max(row['difference'] for row in differences)
    print(stem,error,a)
    assert error<1e-7
    for i,j in zip(a,x):
        for metric,d in [('dx_mm',3),('alpha',3),('delta_k_Pa',2),('p0_drop_Pa',2),('loss_coefficient',2)]:
            assert round(i[metric],d)==round(j[metric],d)
if __name__=='__main__':
    for stem in sys.argv[1:] or ['sst_fine']:paired(stem)
