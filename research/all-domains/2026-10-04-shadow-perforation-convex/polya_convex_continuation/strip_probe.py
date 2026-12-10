"""Floating diagnostic for the infinite strip, per unit longitudinal length.
Not a continuum certificate; not a finite-domain eigenvalue computation.
Width is one, and E = pi^2 * z^2.
"""
import json
from pathlib import Path
import numpy as np
from scipy.integrate import quad


def p(x, n):
    a = n * np.pi
    if abs(x) < 1e-10:
        xf = 2.0 if n % 2 else 0.0
    else:
        xf = x / np.tanh(x / 2) if n % 2 else x * np.tanh(x / 2)
    return 4 * xf * a * a / (x*x + a*a)**2


def probe(z):
    E = (np.pi*z)**2
    modes = np.arange(1, int(z)+1)
    ks = np.sqrt(np.maximum(0.0, E - (modes*np.pi)**2))
    count = float(ks.sum()/np.pi)
    if count == 0:
        return None
    S = float(np.sum((modes*np.pi)**2*ks+ks**3/3)/np.pi)
    B = sum(quad(lambda x: p(x,int(n)),0,float(q),epsabs=2e-11,epsrel=2e-11)[0] for n,q in zip(modes,ks))/np.pi
    cut = 4*sum(quad(lambda x: p(x,int(n))/(x*x+(n*np.pi)**2),0,float(q),epsabs=2e-12,epsrel=2e-11)[0] for n,q in zip(modes,ks))/np.pi
    R = 1/np.pi-cut
    mean = S/(count*E)
    target = 2*count/E*(1-1/(4*mean-1))
    return dict(z=float(z),E=float(E),count=count,r=mean,t=E/(4*np.pi*count),B=B,R=R,ER_over_B=E*R/B,R_over_fulltarget=R/target if target>0 else None,R_over_lineartarget=R*E/(count*(2*mean-1)) if mean>.5 else None)


def main():
    zs = np.unique(np.r_[np.linspace(1.0001,4,501), np.linspace(4,10,121), np.arange(2,11)-1e-7,np.arange(2,11)+1e-7])
    rows = [probe(z) for z in zs]
    result = dict(status='floating infinite-strip diagnostic',width=1.0,rows=rows,minima={key:min(rows,key=lambda r:r[key]) for key in ['ER_over_B','R_over_fulltarget','R_over_lineartarget']})
    out=Path(__file__).with_name('strip_probe.json')
    out.write_text(json.dumps(result,indent=2))
    print(json.dumps(result['minima'],indent=2))
if __name__=='__main__':
    main()
