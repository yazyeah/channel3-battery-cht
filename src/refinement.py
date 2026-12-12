"""Unequal-refinement spatial trends. Report changes without assuming formal asymptotic order."""
import sys,math
from scipy.optimize import brentq
from audit import ROOT,readj,write,table
import numpy as np
from decimal import Decimal, localcontext

def gci(data,nn):
    c,m,f=data
    nc,nm,nf=nn
    r21=(nf/nm)**(1./3.)
    r32=(nm/nc)**(1./3.)
    result=dict(coarse=c,medium=m,fine=f,step_cm=m-c,step_mf=f-m,
                change_pct=100.*abs(f-m)/abs(f),r21=r21,r32=r32,
                trend='monotone' if (m-c)*(f-m)>0 else 'non-monotone',
                p='',limit='',gci_abs='',gci_pct='')
    if result['trend']=='monotone':
        R=(c-m)/(m-f)
        def func(p):
            return np.expm1(p*np.log(r32))/(-np.expm1(-p*np.log(r21)))-R
        if func(.001)*func(30.)<0:
            p=brentq(func,.001,30.)
            extrap=f+(f-m)/(r21**p-1.)
            bound=1.25*abs(extrap-f)
            # Second calculation as a high-precision three-term interpolation.
            with localcontext() as ctx:
                ctx.prec=42
                c1,m1,f1=[Decimal(str(v)) for v in data]
                a,b,g=[Decimal(n)**(-Decimal(1)/3) for n in nn]
                def residual(o):return (c1-m1)/(m1-f1)-(a**o-b**o)/(b**o-g**o)
                left=Decimal('.0001')
                right=Decimal('30.')
                for _ in range(104):
                    z=(left+right)/2
                    if residual(z)>0:left=z
                    else:right=z
                lim=(f1*b**z-m1*g**z)/(b**z-g**z)
                assert abs(float(z)-p)<1e-6 and abs(float(lim)-extrap)<1e-7
            result.update(p=p,limit=extrap,gci_abs=bound,gci_pct=bound/abs(f)*100.)
        else:result['trend']='no positive fit'
    return result

def calculate(study='sst',letter='a'):
    z=[]
    for lev in ('coarse','medium','fine'):
        path=ROOT/'results'/(study+'_'+lev+'_'+letter)
        r=readj(path/'summary.json')
        assert r['tests_failed']==0
        w=readj(path/'wall_stats.json')
        r.update(entrance_100=sum(row['first100mm_W'] for row in w)/r['qfluid']*100.,
             wall_qmax=max(row['peak_flux_W_m2'] for row in w),
             shear_max=max(row['peak_shear_Pa'] for row in w))
        z.append(r)
    rows=[]
    for k in ('t_peak','t_mean','Tmix','dTmix','base_T_avg','mean_spread','peak_spread','pdrop','total_drop',
              'face_total_drop','power_mW','vmax','qfluid','qcontact','t_pla_max','t_fl_max','entrance_100',
              'wall_qmax','shear_max'):
        vals=[r[k] for r in z]
        rows.append(dict(quantity=k,**gci(vals,[r['n'] for r in z])))
    dir=ROOT/'results'/'verification'
    dir.mkdir(exist_ok=True,parents=True)
    table(dir/f'{study}_grid_{letter}.csv',rows)
    for r in rows:
        print('%18s'%(r['quantity']),r['trend'],'medium to fine',round(r['step_mf'],6),'p',round(r['p'],3) if r['p'] else '-','GCI_abs',round(r['gci_abs'],6) if r['p'] else '-')
    return rows

if __name__=='__main__':calculate(*sys.argv[1:])

