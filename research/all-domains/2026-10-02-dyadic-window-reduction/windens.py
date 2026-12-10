# Largest known window densities theta(sigma) = sup (N(E)-N(sigma^2 E))/Q over explicit domains:
# disks and rectangles (aspect a). Q = |Omega| E/(4 pi).
import numpy as np
from scipy.special import jn_zeros
zs=[]
for n in range(0,40):
    for z in jn_zeros(n, 30):
        zs += [z] if n==0 else [z,z]
zs=np.sort(np.array(zs))
def disk(sig):
    best=0
    for x in zs[zs<60]:            # E = x^2 (radius 1): count zeros in [sig x, x], Q = x^2/4
        xx=x*(1+1e-12); c=np.sum((zs>=sig*xx)&(zs<=xx)); best=max(best,c/(xx*xx/4))
    return best
def rect(sig, a):                  # sides pi x a*pi ; eigenvalues m^2 + n^2/a^2 ; area pi^2 a ; Q = pi a E/4
    m=np.arange(1,80); ev=np.sort((m[:,None]**2+(m[None,:]/a)**2).ravel()); best=0
    for E in ev[:3000]:
        E=E*(1+1e-12); c=np.sum((ev>=sig*sig*E)&(ev<=E)); best=max(best,c/(np.pi*a*E/4))
    return best
if __name__=="__main__":
  for sig in [0.5,0.55,0.6,0.65,0.7,0.75,0.8,0.85,0.9,0.95]:
    d=disk(sig); r=max(rect(sig,a) for a in [1,1.2,1.5,2,3,np.sqrt(2),np.sqrt(3)])
    print('%.2f disk %.4f rect %.4f 1-s^2 %.4f'%(sig,d,r,1-sig*sig), flush=True)
