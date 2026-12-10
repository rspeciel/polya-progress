# (C_B) on unions: unit square + n equal disks of radius r (thin-margin style configurations, cf. F-DEN-02)
import numpy as np, math
from bergman_rect import rect_bergman, rect_modes
from disk_spectrum import disk_modes
K=500
md=rect_modes(1,1,4*np.pi*K*1.6+200)[:K+50]
lsq=np.array([l for l,m,n in md]); hsq=4*rect_bergman(1,1,90,240,[(m,n) for l,m,n in md])/lsq
ld=[];hd=[]
for n,s,j in disk_modes(4000.0):
    if n==0: ld.append(j*j);hd.append(16/j**4)
    else: ld+=[j*j]*2; hd+=[8*(n+1)/j**4]*2
ld=np.array(ld);hd=np.array(hd)
worst=(9,None)
for nd in [1,2,5,10,20,50,100,200]:
  for r in np.linspace(0.02,0.4,77):
    lam=np.concatenate([lsq]+[ld/r**2]*nd); h=np.concatenate([hsq]+[hd*r*r]*nd)
    o=np.argsort(lam,kind='stable'); lam=lam[o]; h=h[o]
    Api=(1+nd*math.pi*r*r)/math.pi
    cut_lim=min(lsq[-1],ld[-1]/r**2)*0.6
    cs=np.cumsum(h); csl=np.cumsum(lam)
    for k in range(1,len(lam)):
        L=lam[k-1]
        if L>cut_lim: break
        if abs(lam[k]-L)<1e-9*L: continue
        lb=csl[k-1]/k; S=Api-cs[k-1]
        ratio=(2*k*(1/L+1/(4*lb-L))+S)/(4*k/L)
        if ratio<worst[0]: worst=(ratio,(nd,round(r,4),k,round(math.pi*Api*L/(4*math.pi*k),4)))
print("square + n disks: worst (C_B) ratio",worst[0]," at (n,r,k,Polya t)=",worst[1])
