import numpy as np
from scipy import special, optimize
from heat_tests import spec_from_eigs, report
def annulus_eigs2(beta,kmax):
    b=1/np.sqrt(np.pi*(1-beta**2)); a=beta*b
    lams=[];mults=[]
    for n in range(0,600):
        # normalized cross product: divide Y terms to avoid overflow; use phase form
        def f(k):
            ja,jb=special.jv(n,k*a),special.jv(n,k*b); ya,yb=special.yv(n,k*a),special.yv(n,k*b)
            return (ja*yb-ya*jb)/np.sqrt((ja**2+ya**2)*(jb**2+yb**2))
        kmin=max(0.05,(n-2)/b*0.9) if n>5 else 0.05
        ks=np.linspace(kmin,kmax,int((kmax-kmin)*60)+200); v=f(ks)
        ok=np.isfinite(v)
        roots=[optimize.brentq(f,ks[i],ks[i+1]) for i in range(len(ks)-1) if ok[i] and ok[i+1] and np.sign(v[i])!=np.sign(v[i+1]) and abs(v[i]-v[i+1])<1.5]
        if not roots and n*1.0/b>kmax: break
        lams+=[r*r for r in roots]; mults+=[1 if n==0 else 2]*len(roots)
    return np.array(lams), np.array(mults,float),a,b
for beta in [0.02,0.2,0.5,0.8,0.95]:
    kmax=np.sqrt(6000)
    lams,mults,a,b=annulus_eigs2(beta,kmax)
    N=mults[lams<=6000].sum(); P=2*np.pi*(a+b)
    print(beta,"count to 6000:",N," two-term Weyl:",6000/(4*np.pi)-P*np.sqrt(6000)/(4*np.pi))
    t=np.geomspace(1e-2,2.0,200)
    Z,Z1,Z2=spec_from_eigs(lams,mults,t); report(f"annulus a/b={beta} (fixed)",t,Z,Z1,Z2)
