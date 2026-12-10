"""Floating annulus diagnostics with exact radial integral formulae.
Not an interval or finite-element certificate. No asymptotic tail is inserted:
the shadow uses the supplied area-trace identity minus the finite cut.
"""
from pathlib import Path
import json
import numpy as np
from scipy.special import jv,yv,jvp,yvp
from scipy.optimize import brentq


def annulus(a, width_frequency=25.0):
    kmax=width_frequency/(1-a)
    step=np.pi/(8*(1-a))
    data=[]
    for n in range(int(kmax)+1):
        def coeff(k):
            j,y=jv(n,a*k),yv(n,a*k)
            if np.isinf(y): return 0., np.sign(y)
            d=np.hypot(j,y)
            return j/d,y/d
        def ff(k):
            j,y=coeff(k)
            return jv(n,k)*y-yv(n,k)*j
        # Eigenfrequencies are strictly above angular order and pi/(1-a)
        # is not used as a lower bound, avoiding any radial-potential convention.
        lo=max(1e-4, float(n))
        grid=np.arange(lo,kmax+step,step)
        grid=grid[grid<=kmax]
        if len(grid)==0 or grid[-1]<kmax: grid=np.append(grid,kmax)
        prev=float(grid[0]); fp=ff(prev)
        for cur in grid[1:]:
            fc=ff(cur)
            if np.isfinite(fp) and np.isfinite(fc) and fp*fc<0:
                z=brentq(ff,prev,float(cur),xtol=2e-12)
                j,y=coeff(z)
                d0=np.hypot(jv(n,a*z),yv(n,a*z))
                da=-2/(np.pi*a*d0) if np.isfinite(d0) else 0.
                db=z*(jvp(n,z)*y-yvp(n,z)*j)
                I=(db*db-a*a*da*da)/(2*z*z)
                lp=(a**(n+1)*da-db)/(z*z)
                jp=-np.expm1((2*n+2)*np.log(a))/(2*n+2)
                pp=lp*lp/(I*jp)
                if n:
                    lm=(a*da-a**n*db)/(z*z)
                    jm=a*a*(-np.log(a)) if n==1 else (a*a-a**(2*n))/(2*n-2)
                    pm=lm*lm/(I*jm)
                    mult=2; ps=pp+pm
                else:
                    mult=1;ps=pp
                if not (I>0 and -1e-8<=ps<=mult+1e-6):
                    raise ValueError((a,n,z,I,ps))
                data.append((z*z,mult,ps,n))
            prev=float(cur);fp=fc
    data.sort()
    K=S=P=cut=0.
    vals=[]
    for E,m,ps,n in data:
        K+=m;S+=m*E;P+=ps;cut+=4*ps/E
        shadow=1-a*a-cut
        vals.append(dict(E=E,k=int(K),r=S/(K*E),P=P,shadow=shadow,
                         tail_ratio=E*shadow/P,
                         linear_ratio=E*shadow/(2*S/E-K) if 2*S/E>K else None))
    return dict(a=a,kmax=kmax,cuts=len(vals),last_rank=int(K),
                minimum_tail_ratio=min(vals,key=lambda v:v['tail_ratio']),
                first_cut=vals[0])

if __name__=='__main__':
    out=[]
    for a in [.01,.1,.3,.5,.8,.95]:
        result=annulus(a)
        out.append(result)
        print(json.dumps(result),flush=True)
    Path(__file__).with_name('annulus_probe.json').write_text(json.dumps(out,indent=2))
