# Abstract spectrum: k-fold cluster at mu=1 (area A=2 pi k so Li-Yau is tight at k),
# a gap to 2, then a Weyl-density continuation with a perimeter-like deficit beta*sqrt(z).
# Check: Li-Yau (Riesz-1), Yang's first inequality (d=2), heat trace (shape 2),
# then the shape-3 functional  int z e^{-tz} W(z) dz  and L''.
import numpy as np
k=400; mu=1.0; A=2*np.pi*k/mu
beta=float(__import__('sys').argv[1]) if len(__import__('sys').argv)>1 else 0.5
# continuation: N(z)=floor(A z/(4pi) - beta*k*sqrt(z/mu)) for z>=2, but never below k
zs=np.linspace(2,4000,4000000)
Ncont=np.maximum(k,np.floor(A*zs/(4*np.pi)-beta*np.sqrt(k)*np.sqrt(zs)))
# eigenvalue list: k copies of mu, then jumps of Ncont
lam=[mu]*k
jumps=np.nonzero(np.diff(Ncont))[0]
for i in jumps:
    lam+= [zs[i+1]]*int(Ncont[i+1]-Ncont[i])
lam=np.array(lam); n=len(lam)
# Li-Yau check: sum_{j<=m} lam_j >= 2 pi m^2/A
cs=np.cumsum(lam); m=np.arange(1,n+1)
print("Li-Yau min ratio:", (cs/(2*np.pi*m**2/A)).min())
# Yang (d=2): sum_{j<=m}(lam_{m+1}-lam_j)(lam_{m+1}-3lam_j) <= 0
c1=np.cumsum(lam); c2=np.cumsum(lam**2)
L1=lam[1:]; mm=np.arange(1,n)
yang=mm*L1**2-4*L1*c1[:-1]+3*c2[:-1]
print("Yang max (need <=0):", yang.max(), " fraction violated:", (yang>1e-9).mean())
t=np.geomspace(0.02,5,300)
Z=np.array([np.exp(-tt*lam).sum() for tt in t])
Z1=np.array([-(lam*np.exp(-tt*lam)).sum() for tt in t])
Z2=np.array([(lam**2*np.exp(-tt*lam)).sum() for tt in t])
D=A/(4*np.pi*t)-Z; D1=-A/(4*np.pi*t**2)-Z1
print("shape 2 (Kac) min D:", D.min())
print("shape 3: max tD'/D:", (t*D1/D).max(), "at t=", t[np.argmax(t*D1/D)])
L2=-4*np.pi*(2*Z1+t*Z2); print("max L'' (scaled):", (L2/A).max())
from scipy.special import gammaincc, gamma as G
for s in [2.2, 2.5, 19/7, 3.0]:
    a=s-2
    vals=[]
    for tt in np.geomspace(0.05,5,200):
        lhs=A*G(a+2)/(4*np.pi*tt**(a+2)); rhs=np.sum(gammaincc(a+1,tt*lam))*G(a+1)/tt**(a+1)
        vals.append((lhs-rhs)/lhs)
    print(f"shape {s:.3f}: min relative margin {min(vals):+.4f}")
