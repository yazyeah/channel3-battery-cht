"""Limiting thermal response of the unchanged stack with an isothermal base.

Two independent representations are used. A cosine series on the continuum
domain provides the field. A tensor-product finite-volume system computes the
same response on successively finer quarter domains, with all faces integrated.
All input coordinates are metres and the heat rates are for the full 12 cells.
"""
from pathlib import Path
import csv
import math
import json
import sys
import numpy as np
from scipy.optimize import minimize_scalar, brentq
from scipy.linalg import eigh_tridiagonal
from geometry import ROOT

L, W, H = .336, .148, .115
K = 14.9
KZ = .9
AIR = 300.
H_FILM = 5.
Q = 24000.
TIN = 293.15
AREA = L * W
POWER = AREA * H * Q
OUT = ROOT / 'results/ideal'


def write_rows(path, rows):
    with path.open('w', encoding='utf8', newline='') as fp:
        w = csv.DictWriter(fp,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def symmetric_modes(dim, count):
    # cos(k x) on 0 <= x <= dim/2.  Symmetry at 0, Newton cooling at dim/2.
    a = dim / 2
    beta = H_FILM * a / K
    t = np.array([brentq(lambda r:r*np.sin(r)-beta*np.cos(r),j*np.pi,(j+.5)*np.pi,
                         xtol=1.e-14) for j in range(count)])
    assert max(abs(t*np.sin(t)-beta*np.cos(t))) < 1.e-8
    integral = np.sinc(t / np.pi)
    average_square = .5*(1.+np.sinc(2*t/np.pi))
    return t/a, integral, integral/average_square


class Plane:
    def __init__(self, n, tb):
        x,ax,px = symmetric_modes(L,n)
        y,ay,py = symmetric_modes(W,n)
        lam = np.sqrt(K * (x[:,None]**2 + y[None,:]**2)/KZ)
        om = np.exp(-lam * H)
        gain = px[:,None]*py[None,:]
        uniform = Q * gain / (KZ*lam*lam)
        # T-Tair = uniform + D exp(-lambda z) + U exp[-lambda(H-z)].
        # At z=0 the value is prescribed, at z=H outward heat equals film loss.
        # Solve both coefficient equations simultaneously by Cramer's rule.
        a,b,c,d = 1.,om,(H_FILM-KZ*lam)*om,H_FILM+KZ*lam
        r0 = gain*(tb-AIR)-uniform
        r1 = -H_FILM*uniform
        det = a*d-b*c
        down = (d*r0-b*r1)/det
        up = (a*r1-c*r0)/det
        assert np.max(abs(a*down+b*up-r0))<1.e-10
        assert np.max(abs(c*down+d*up-r1))<1.e-10
        self.x,self.y,self.lam,self.P,self.D,self.U = x,y,lam,uniform,down,up
        self.weight = ax[:,None]*ay[None,:]
        self.tb = tb
        self.ax,self.ay = ax,ay
        self.avg_z = uniform + (down+up)*(-np.expm1(-lam*H))/(lam*H)

    def z(self,h):
        return self.P+self.D*np.exp(-self.lam*h)+self.U*np.exp(-self.lam*(H-h))

    def at(self, x,y,h):
        return AIR + np.cos(self.y*y) @ (np.cos(self.x*x) @ self.z(h))

    def mid_plane(self, x,z):
        # y=0, x may be positive or negative.
        terms = np.stack([self.z(h).sum(axis=1) for h in z])
        field = AIR + terms @ np.cos(np.outer(self.x,x))
        field[np.isclose(z,0.,atol=1.e-13)] = self.tb
        return field

    def metrics(self):
        peak = minimize_scalar(lambda u:-self.at(0.,0.,u),bounds=(0.,H),method='bounded',options={'xatol':1.e-13})
        om = np.exp(-self.lam*H)
        bottom = AREA*KZ * np.sum(self.weight*self.lam*(om*self.U-self.D))
        top = H_FILM * AREA * np.sum(self.weight*self.z(H))
        side_x = 2*W*H*H_FILM * (np.cos(self.x*L*.5) @ self.avg_z @ self.ay)
        side_y = 2*L*H*H_FILM * (self.ax @ self.avg_z @ np.cos(self.y*W*.5))
        mean = AIR + np.sum(self.weight*self.avg_z)
        return dict(tb_K=self.tb,peak_K=-peak.fun,z_mm=1000.*peak.x,mean_K=mean,base_W=bottom,
                    top_W=top,side_W=side_x+side_y,closure_W=POWER-bottom-top-side_x-side_y)


def matrix_axis(length, n, k, fixed=False):
    # Integrated balance divided by the cell volume. Axis origin is the symmetry
    # plane for x and y or a fixed-temperature base for z.
    dx = length/n
    diag = np.full(n,2*k/dx**2)
    face = 1./(1./H_FILM+.5*dx/k)
    diag[-1] = k/dx**2+face/dx
    diag[0] = (3. if fixed else 1.) * k / dx**2
    eig, v = eigh_tridiagonal(diag, np.full(n-1,-k/dx**2))
    assert eig.min()>0
    return eig,v,v.sum(axis=0),face


def finite(n, tb, return_plane=False):
    nx,ny,nz = 2*n,n,2*n
    x,px,cx,hx = matrix_axis(.5*L,nx,K)
    y,py,cy,hy = matrix_axis(.5*W,ny,K)
    z,pz,cz,hz = matrix_axis(H,nz,KZ,True)
    dz = H/nz
    load = Q*cz+(tb-AIR)*2*KZ/dz**2*pz[0,:]
    xy = x[:,None]+y[None,:]
    amp = cx[:,None]*cy[None,:]
    # Apply the inverse 3-D operator to a constant heat source plus the
    # nonhomogeneous bottom face. Contract the requested section as we go.
    avg,centre,xside,yside = np.zeros((4,nz))
    half = np.empty((nx,nz))
    left = np.outer(px[0,:],py[0,:])
    xs = np.outer(px[-1,:],cy/ny)
    ys = np.outer(cx/nx,py[-1,:])
    for i,w in enumerate(z):
        a = load[i]*amp/(xy+w)
        centre[i] = np.sum(a*left)
        avg[i] = np.sum(a*amp)/(nx*ny)
        xside[i] = np.sum(a*xs)
        yside[i] = np.sum(a*ys)
        half[:,i] = a @ py[0,:]
    tm = pz @ avg
    vm = pz @ centre
    peak = int(np.argmax(vm))
    assert 0<peak<nz-1
    v0,v1,v2 = vm[peak-1:peak+2]
    curvature = v0-2.*v1+v2
    dx = .5*(v0-v2)/curvature
    zmax = (peak+.5+dx)*dz
    vmax = v1-.5*dx*dx*curvature
    flux = 2*KZ*(tm[0]-(tb-AIR))/dz*AREA
    top = hz*AREA*tm[-1]
    side = 2*W*H*hx*(cz @ xside)/nz + 2*L*H*hy*(cz @ yside)/nz
    diff = POWER-flux-top-side
    assert abs(diff)<1.e-6,diff
    mid = AIR+px @ half @ pz.T
    assert abs(mid.max()-AIR-vm.max())<1.e-9
    assert np.max(np.diff(mid,axis=0))<1.e-8 or np.argmax(mid.max(axis=1))==0
    values = dict(n=n,tb_K=tb,volumes=nx*ny*nz,peak_K=AIR+vmax,z_mm=1000.*zmax,
                  mean_K=AIR+tm.mean(),base_W=flux,top_W=top,side_W=side,closure_W=diff)
    if return_plane:
        return values,mid.T
    return values


def controls():
    a,b = [json.loads((ROOT/f'results/sst_fine_{rep}/summary.json').read_text()) for rep in 'ab']
    assert a==b and a['base_T_min']>TIN
    return [TIN,a['base_T_min'],a['base_T_avg'],a['base_T_max']]


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    records,checks,discretised = [],[],[]
    for i,tb in enumerate(controls()):
        low = Plane(64,tb).metrics()
        ideal = Plane(128,tb)
        ref = ideal.metrics()
        records.append(ref)
        assert abs(ref['closure_W'])<1e-6,ref
        levels = [finite(n,tb) for n in [16,32,64]]
        numeric,mid = finite(96,tb,True)
        levels.append(numeric)
        discretised.extend(levels)
        for k in ('peak_K','z_mm','base_W','top_W','side_W','mean_K'):
            ext = numeric[k]+(numeric[k]-levels[-2][k])/((96/64)**2-1)
            checks.append(dict(base_K=tb,metric=k,cosine_64=low[k],cosine_128=ref[k],
                                finest_fv=numeric[k],extrapolated=ext,difference=ext-ref[k]))
            assert abs(low[k]-ref[k])<3.e-5,(k,low[k],ref[k])
            assert abs(ref[k]-ext)<(0.0015 if k=='z_mm' else 3.e-5),(k,ext,ref[k])
        # The finite-volume section uses the first y centre, displaced from
        # the symmetry plane. Sample the continuum solution on the same grid.
        x = (np.arange(192)+.5)*(.5*L)/192
        zz = (np.arange(192)+.5)*H/192
        coeff = np.stack([ideal.z(z) @ np.cos(ideal.y*(.5*W/192)) for z in zz])
        analytic = AIR + coeff @ np.cos(np.outer(ideal.x,x))
        error = abs(mid-analytic)
        assert error.max()<.003, error.max()
        print('constant base',i,ref,'largest section error',error.max(),flush=True)
        np.savez(OUT/f'section_{i}.npz',x=x,z=zz,analytic=analytic,finite=mid)
    write_rows(OUT/'limits.csv',records)
    write_rows(OUT/'independent.csv',checks)
    write_rows(OUT/'volumes.csv',discretised)
    ref = json.loads((ROOT/'results/sst_fine_a/summary.json').read_text())
    peak = ref['t_peak']
    assert records[1]['peak_K']<peak<records[-1]['peak_K']
    print('Reference less ideal peak',peak-records[0]['peak_K'],'K.',flush=True)


if __name__=='__main__':
    main()
