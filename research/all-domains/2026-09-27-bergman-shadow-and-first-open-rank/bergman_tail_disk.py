# Test the "Bergman tail criterion" on the unit disk (A=pi, A/pi=1).
# h for real ONB: n=0: 16/j^4 ; n>=1: two real modes each 8(n+1)/j^4.
import numpy as np
from disk_spectrum import disk_modes
LMAX=4.0*6000*1.2
modes=disk_modes(LMAX)
lam=[];h=[]
for n,s,j in modes:
    if n==0: lam.append(j*j); h.append(16/j**4)
    else:
        lam+= [j*j,j*j]; h+=[8*(n+1)/j**4]*2
lam=np.array(lam);h=np.array(h)
o=np.argsort(lam,kind='stable');lam=lam[o];h=h[o]
# total sum check: sum over all modes = 1 exactly (Rayleigh sums); truncated sum:
print("truncated sum h =",h.sum()," (exact total 1)")
K=6000
cs=np.cumsum(h); csl=np.cumsum(lam)
print(" k      L        tPolya   refinedLB(t)  cut=sum_{j<=k}h   4k/L    S_k=1-cut   RHS=2k(1/L-1/(4lb-L))  S_k/RHS")
rows=[]
for k in list(range(1,21))+[30,50,100,200,500,1000,2000,3000,4000,5000,6000]:
    L=lam[k-1]; lb=csl[k-1]/k
    cut=cs[k-1]; S=1-cut
    RHS=2*k*(1/L-1/(4*lb-L))
    t=np.pi*L/(4*np.pi*k)  # A*lambda/(4 pi k) with A=pi
    # refined bound: A/pi >= 2k(1/L+1/(4lb-L)) -> gives t>= ...
    ref=2*k*(1/L+1/(4*lb-L))
    rows.append((k,L,t,ref,cut,4*k/L,S,RHS,S/RHS if RHS>0 else np.inf))
    print(f"{k:5d} {L:10.3f} {t:8.5f} {ref:10.6f} {cut:10.6f} {4*k/L:9.6f} {S:10.6f} {RHS:12.6f} {S/RHS if RHS>0 else float('inf'):8.4f}")
# asymptotics: sqrt(L)*S_k and sqrt(L)*RHS
print()
for k in [500,1000,2000,4000,6000]:
    L=lam[k-1]; lb=csl[k-1]/k; S=1-cs[k-1]; RHS=2*k*(1/L-1/(4*lb-L))
    print(k, "sqrtL*S_k=%.4f  sqrtL*RHS=%.4f  sqrtL*(1-4k/L)=%.4f"%(np.sqrt(L)*S,np.sqrt(L)*RHS,np.sqrt(L)*(1-4*k/L)))
