# Heat-trace tests for the gamma ladder on exactly solvable planar domains (area normalized to 1).
# D(t)=A/(4 pi t)-Z(t), L(t)=A-4 pi t Z(t)=4 pi t D(t), J(t)=A-<1,e^{-tH}1>.
# Shape 3 (G_3=1)  <=> t D'(t) <= D(t) for all t   (equivalently L(t)/t^2 nonincreasing)
# H : D'(t) <= 0                                     (equivalently L(t)/t nonincreasing)
# H': L''(t) <= 0  (L concave)                        H' => H => shape 3
# Annuli: see annulus_check.py. Run from the project root; needs numpy and scipy.
import numpy as np
from scipy import special, optimize
A=1.0
def spec_from_eigs(lams, mults, t):
    e=np.exp(-np.outer(t,lams))*mults
    Z=e.sum(1); Z1=-(e*lams).sum(1); Z2=(e*lams**2).sum(1)
    return Z,Z1,Z2
def report(name, t, Z, Z1, Z2, Q=None):
    D=A/(4*np.pi*t)-Z; D1=-A/(4*np.pi*t**2)-Z1
    L=A-4*np.pi*t*Z; L2=-4*np.pi*(2*Z1+t*Z2)
    s3=t*D1/D
    out=f"{name:24s} max tD'/D={s3.max():+.3f}  max D'={D1.max():+.2e}  max L''={L2.max():+.2e}"
    if Q is not None:
        J=A-Q; r=L/J
        out+=f"  min L/J={r.min():.4f} at t={t[np.argmin(r)]:.3g}"
    print(out, flush=True)
    return s3,D1,L2
def rect(rho, t):
    a=np.sqrt(rho); b=1/np.sqrt(rho)
    m=np.arange(1,3000)
    la=(np.pi*m/a)**2; lb=(np.pi*m/b)**2
    def th(l):
        e=np.exp(-np.outer(t,l)); return e.sum(1), -(e*l).sum(1), (e*l**2).sum(1)
    Ta,Ta1,Ta2=th(la); Tb,Tb1,Tb2=th(lb)
    Z=Ta*Tb; Z1=Ta1*Tb+Ta*Tb1; Z2=Ta2*Tb+2*Ta1*Tb1+Ta*Tb2
    mo=np.arange(1,200001,2)
    def q(Lside):
        w=8*Lside/(np.pi**2*mo**2); lam=(np.pi*mo/Lside)**2
        return np.array([np.sum(w*np.exp(-tt*lam)) for tt in t])
    Q=q(a)*q(b)
    return Z,Z1,Z2,Q
def disk(t):
    R=1/np.sqrt(np.pi); lams=[];mults=[]
    for n in range(0,160):
        z=special.jn_zeros(n,60); z=z[z<130]
        if len(z)==0: break
        lams+=list((z/R)**2); mults+=[1 if n==0 else 2]*len(z)
        if n==0: Ql=(z/R)**2; Qw=4/z**2
    lams=np.array(lams); mults=np.array(mults,float)
    Z,Z1,Z2=spec_from_eigs(lams,mults,t)
    Q=np.array([np.sum(Qw*np.exp(-tt*Ql)) for tt in t])
    return Z,Z1,Z2,Q
if __name__=="__main__":
    t=np.geomspace(2e-3,2.0,300)
    for rho in [1.0,0.5,0.2,0.05,0.01]:
        Z,Z1,Z2,Q=rect(rho,t); report(f"rectangle aspect {rho}",t,Z,Z1,Z2,Q)
    Z,Z1,Z2,Q=disk(t); report("disk",t,Z,Z1,Z2,Q)
