"""Independent solid conduction check, not a replacement for any conjugate field.
Separation of variables uses only the computed bottom-face temperature as Dirichlet data.
Continuous side and top faces have the same Robin condition as the 3-D solver.
"""
from pathlib import Path
import numpy as np
from scipy.optimize import brentq, minimize_scalar
import json,sys
from audit import ROOT,readj,write,table
from plates import Data

def robin_modes(L,n,mid,modes,conductivity,h):
    a=.5*L
    Bi=h*a/conductivity
    roots=np.array([brentq(lambda t: t-i*np.pi/2-np.arctan2(Bi,t),i*np.pi/2,(i+1)*np.pi/2,xtol=5e-15) for i in range(modes)])
    k=roots/a
    odd=np.arange(modes)%2==1
    norm=a*(1+np.where(odd,-1.,1.)*np.sinc(2*roots/np.pi))
    def basis(x):
        phase=np.outer(x,k)
        return np.where(odd[None,:],np.sin(phase),np.cos(phase))
    phi=basis(mid)
    step=L/n
    integral=phi*step*np.sinc(k[None,:]*step/(2*np.pi))
    proj=(integral/norm).T
    constant=np.where(odd,0.,2*a*np.sinc(roots/np.pi)/norm)
    assert np.allclose(proj.sum(axis=1),constant,atol=2e-13)
    return k,phi,proj,constant,basis,norm

def solution(base,z,N,ambient,q):
    H=.115
    ny,nx=base.shape
    L=.336
    W=.148
    h=5.
    kx,ky,kz=14.9,14.9,.9
    x=(np.arange(nx)+.5)*L/nx-L*.5
    y=(np.arange(ny)+.5)*W/ny-W*.5
    k1,bx,px,cx,fx,nmx=robin_modes(L,nx,x,N,kx,h)
    k2,by,py,cy,fy,nmy=robin_modes(W,ny,y,N,ky,h)
    d=np.sqrt((ky*k2[:,None]**2+kx*k1[None,:]**2)/kz)
    P=q*cy[:,None]*cx[None,:]/(kz*d*d)
    exp=np.exp(-d*H)
    b=h/kz
    rhs=py@(base-ambient)@px.T-P
    B=(-b*P+(d-b)*exp*rhs)/((d+b)+(d-b)*exp**2)
    A=rhs-B*exp
    assert np.max(abs((b-d)*A*exp+B*(d+b)+b*P))<1.e-10
    def at(height):return P+A*np.exp(-d*height)+B*np.exp(-d*(H-height))
    def mid(height):return ambient+float((fy([0.])@at(height)@fx([0.]).T)[0,0])
    hot=minimize_scalar(lambda t:-mid(t),bounds=(0,H),method='bounded',options=dict(xatol=1e-12))
    M=ambient+np.stack([by@at(hh)@bx.T for hh in z])
    area_weight=cy[:,None]*nmy[:,None]*cx[None,:]*nmx[None,:]
    mean=ambient+np.sum(area_weight*(P+(A+B)*(1.-exp)/(d*H)))/(L*W)
    Qtot=np.sum(kz*area_weight*d*(B*exp-A))
    Qtop=h*np.sum(area_weight*at(H))
    return M,dict(modes=N,centre_peak=-hot.fun,centre_peak_z_mm=hot.x*1000,
                  Qbottom=Qtot,Qtop=Qtop,average_temperature=mean,max_sample=M.max(),min_sample=M.min())

def integrated(d):
    Q=d.stats['qcontact']
    heat=d.cfg.get('q',24000.)
    area=.336*.148
    kcal=.9
    Tb=d.stats['base_T_avg']
    side=[]
    for name in ['cell-end','cell-flank']:
        height=d.wall[name+'__x'][:,2]
        power=-d.wall[name+'__Q']
        side.extend(zip(height.tolist(),power.tolist()))
    z=sorted(set(i for i,_ in side))
    dz=np.diff(np.r_[0,z,.115])
    def mean_T(h):
        return Tb+(h*Q-.5*heat*area*h**2+sum(max(h-loc,0)*u for loc,u in side))/(kcal*area)
    def G(h):
        return Q-heat*area*h+sum(u for loc,u in side if loc<=h)
    top=mean_T(.115)
    qtop=-d.wall['cell-top__Q'].sum()
    pt=minimize_scalar(lambda t:-mean_T(t),bounds=(0,.115),method='bounded')
    # Net outward flow at the top equals minus the downward power G.
    assert abs(G(.115)+qtop)<.0002
    return dict(Qbase=Q,Qtop=qtop,Qside=sum(u for _,u in side),Ttop_1D=top,Ttop_Fluent=d.stats['top_T_avg'],
                top_delta=top-d.stats['top_T_avg'],G_top=G(.115),peak_plane_T=-pt.fun,peak_plane_z_mm=pt.x*1e3,
                cell_effective_resistance=(d.stats['t_peak']-Tb)/d.stats['qgen'])
def test(job):
    d=Data(job)
    assert not d.cfg.get('positions')
    out=d.path
    nx,ny,nz=d.info['settings'][-3:]
    nx*=12
    base=d.wall['cell-base__x']
    order=np.lexsort((base[:,0].round(8),base[:,1].round(8)))
    ordered=base[order].reshape(ny,nx,3)
    assert np.allclose(ordered[:,:,0],.015+.336*(np.arange(nx)+.5)/nx)
    assert np.allclose(ordered[:,:,1],-.074+.148*(np.arange(ny)[:,None]+.5)/ny)
    Tb=d.wall['cell-base__T'][order].reshape(ny,nx)
    mask=d.data['zone']==5
    xyz=d.data['xyz'][mask].reshape(nz,ny,nx,3)*1e-3
    z=xyz[:,0,0,2]
    assert np.allclose(xyz[0,:,:,:2],ordered[:,:,:2])
    Fluent=d.T[mask].reshape(nz,ny,nx)
    answers=[]
    for nm in [24,60,96]:
        M,results=solution(Tb,z,nm,d.cfg.get('ambient',300.),d.cfg.get('q',24000.))
        error=M-Fluent
        results.update(fl_peak=Fluent.max(),delta_peak=M.max()-Fluent.max(),
                       max_abs=np.abs(error).max(),rms=np.sqrt((error**2).mean()),
                       bulk_abs=np.abs(error[z>.01]).max(),hot_plane_abs=np.abs(error[z>.08]).max(),
                       delta_bottom_Q=results['Qbottom']-d.stats['qcontact'])
        answers.append(results)
    table(out/'solid_modes.csv',answers)
    write(out/'balance_1d.json',integrated(d))
    series=[dict(z_mm=1000*z[i],fluent_mean=Fluent[i].mean(),robin_mean=M[i].mean(),
             fluent_max=Fluent[i].max(),robin_max=M[i].max(),rms=np.sqrt((error[i]**2).mean())) for i in range(nz)]
    table(out/'robin.csv',series)
    print(job,answers[-1],integrated(d))
    d.close()
if __name__=='__main__':
    for name in sys.argv[1:]:test(name)

