# Test criterion (C_B): 2k(1/L+1/(4lb-L)) + sum_{j>k} h_j >= 4k/L on unions of disks.
import numpy as np, itertools, sys
from disk_spectrum import disk_modes
base=disk_modes(4.0*3000*1.3)
lam1=[];h1=[]
for n,s,j in base:
    if n==0: lam1.append(j*j); h1.append(16/j**4)
    else: lam1+=[j*j]*2; h1+=[8*(n+1)/j**4]*2
lam1=np.array(lam1);h1=np.array(h1)
def union(radii,kmax):
    lam=[];h=[];tail_exact=0.0
    for r in radii:
        lam.append(lam1/r**2); h.append(h1*r**2)
    lam=np.concatenate(lam);h=np.concatenate(h)
    o=np.argsort(lam,kind='stable');lam=lam[o];h=h[o]
    Atot_over_pi=sum(r*r for r in radii)   # sum_all h exactly (disks)
    cs=np.cumsum(h);csl=np.cumsum(lam)
    res=[]
    Lcut=min(lam1[-1]/r**2 for r in radii)   # only trust k with L well below truncation
    for k in range(1,kmax+1):
        L=lam[k-1]
        if L>0.7*Lcut: break
        lb=csl[k-1]/k
        S=Atot_over_pi-cs[k-1]
        lhs=2*k*(1/L+1/(4*lb-L))+S
        res.append((k,lhs/(4*k/L), (np.pi*Atot_over_pi)*L/(4*np.pi*k)))
    return res
worst=(9,None)
for rho in np.concatenate([np.linspace(0.05,1,96)]):
    res=union([1.0,rho],2500)
    m=min(res,key=lambda x:x[1])
    if m[1]<worst[0]: worst=(m[1],(rho,m))
print("two disks worst ratio (C_B lhs / (4k/L)):",worst)
# many small disks + one big disk, small disks' ground state near top
worst=(9,None)
for nsmall in [1,2,3,5,10,20,50]:
  for rho in np.linspace(0.05,0.6,56):
    res=union([1.0]+[rho]*nsmall,1500)
    m=min(res,key=lambda x:x[1])
    if m[1]<worst[0]: worst=(m[1],(nsmall,rho,m))
print("big disk + n equal small disks worst:",worst)
