# AFJP check on an annulus (multiply connected) + criterion (C_B) + shadow asymptotics
import numpy as np, math
from scipy.special import jv, yv, jvp, yvp
from scipy.optimize import brentq
a=0.3; LAM=30000.0
kmax=math.sqrt(LAM)
def F(n,k): return jv(n,k)*yv(n,k*a)-yv(n,k)*jv(n,k*a)
modes=[]  # (lam, h_real_pair or single)
n=0
while True:
    ks=np.linspace(1e-3,kmax,int(kmax*40)+10)
    vals=F(n,ks)
    roots=[]
    for i in range(len(ks)-1):
        if np.sign(vals[i])!=np.sign(vals[i+1]) and np.isfinite(vals[i]) and np.isfinite(vals[i+1]):
            roots.append(brentq(lambda k:F(n,k),ks[i],ks[i+1],xtol=1e-14))
    if not roots: break
    for k in roots:
        # R(r)=J_n(kr)Y_n(ka)-Y_n(kr)J_n(ka)
        Rp=lambda r: k*(jvp(n,k*r)*yv(n,k*a)-yvp(n,k*r)*jv(n,k*a))
        R1,Ra=Rp(1.0),Rp(a)
        lam=k*k
        N2=(math.pi/lam)*(R1**2-a*a*Ra**2)
        def pm(m):  # m = +-n
            ip=-(2*math.pi/lam)*(R1-a**(m+1)*Ra)
            zm2= 2*math.pi*math.log(1/a) if m==-1 else math.pi*(1-a**(2*m+2))/(m+1)
            return ip*ip/(N2*zm2)
        if n==0:
            modes.append((lam,4*pm(0)/lam))
        else:
            hr=4*(pm(n)+pm(-n))/2/lam
            modes.append((lam,hr)); modes.append((lam,hr))
    n+=1
modes.sort()
lam=np.array([m[0] for m in modes]); h=np.array([m[1] for m in modes])
A=math.pi*(1-a*a); P=2*math.pi*(1+a)
tot=h.sum(); tail_pred=(8/(3*math.pi**2))*P/math.sqrt(LAM)
print("modes:",len(lam)," sum h (lam<=%.0f) = %.6f ; + semiclassical tail %.6f = %.6f ; A/pi = %.6f"%(LAM,tot,tail_pred,tot+tail_pred,A/math.pi))
cs=np.cumsum(h); csl=np.cumsum(lam)
Kmax=int(0.5*len(lam)); worst=9; neg=0; cnt=0; shadow=[]
for k in range(1,Kmax):
    if abs(lam[k]-lam[k-1])<1e-9*lam[k-1]: continue
    L=lam[k-1]; lb=csl[k-1]/k
    S=A/math.pi-cs[k-1]            # uses AFJP equality
    S_direct=tot-cs[k-1]+(8/(3*math.pi**2))*P/math.sqrt(LAM)
    RHS=2*k*(1/L-1/(4*lb-L))
    lhs=2*k*(1/L+1/(4*lb-L))+S_direct
    worst=min(worst,lhs/(4*k/L)); cnt+=1; neg+= (A/math.pi-S_direct)-4*k/L<0
    if k>Kmax/2: shadow.append(math.sqrt(L)*S_direct/P)
print("C_B worst ratio (direct tail) k<=%d: %.4f ; cut<4k/L at %d of %d non-split k"%(Kmax,worst,neg,cnt))
print("sqrt(L)*S_k/P for k in upper half: mean %.4f min %.4f max %.4f (8/(3pi^2)=%.4f)"%(np.mean(shadow),min(shadow),max(shadow),8/(3*math.pi**2)))
