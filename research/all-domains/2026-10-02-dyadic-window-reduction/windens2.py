# Window densities theta(sigma) = sup_E (N(E)-N(sigma^2 E))/Q for explicit spectra.
import numpy as np
from scipy.special import jn_zeros
from scipy.optimize import brentq
from scipy.special import jv
def dens(ev, area, sig):
    ev=np.sort(ev); best=0; arg=None
    for E in ev[:4000]:
        E=E*(1+1e-12); c=np.sum((ev>=sig*sig*E)&(ev<=E)); d=c/(area*E/(4*np.pi))
        if d>best: best=d; arg=E
    return best
def bessel_zeros(nu, k):
    # first k positive zeros of J_nu (nu>=0 real) by bracketing
    zs=[]; x=max(nu,0.5)*0.9+0.5; f=lambda t: jv(nu,t); step=0.05; a=1e-6+nu*0.9
    t=a; ft=f(t)
    while len(zs)<k:
        t2=t+step; f2=f(t2)
        if ft*f2<0: zs.append(brentq(f,t,t2))
        t,ft=t2,f2
    return np.array(zs)
zs=[]
for n in range(0,45):
    z=jn_zeros(n,30); zs+=list(z) if n==0 else list(z)*2
disk=np.array(zs)**2
m=np.arange(1,120)
tri=(16*np.pi**2/9)*(m[:,None]**2+m[:,None]*m[None,:]+m[None,:]**2).ravel()   # side 1
shapes={'disk':(disk,np.pi),'equilateral triangle':(tri,np.sqrt(3)/4)}
for alpha in [np.pi/2, np.pi, 3*np.pi/2, 2*np.pi]:   # sectors (2pi = slit disk)
    ev=[]
    for n in range(1,60):
        nu=n*np.pi/alpha
        if nu>70: break
        ev+=list(bessel_zeros(nu,20)**2)
    shapes['sector %.2fpi'%(alpha/np.pi)]=(np.array(ev),alpha/2)
if __name__=="__main__":
  for sig in [0.5,0.6,0.63,0.65,0.7,0.8,0.9,0.95]:
    print("%.2f "%sig+'  '.join('%s %.4f'%(k,dens(v[0],v[1],sig)) for k,v in shapes.items()), flush=True)
