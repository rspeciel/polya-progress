# (1) exact rational check of the series identity used in the conformal proof of the area-trace identity
# (2) numerical closure checks: truncated sum of h_j + semiclassical tail (8/(3 pi^2)) P / sqrt(Lambda) vs A/pi
from fractions import Fraction as Fr
import numpy as np, math
from bergman_rect import rect_bergman, rect_modes
from disk_spectrum import disk_modes
ok=all(sum(Fr(m+1,(m+n+2)*(n+1)**2) for m in range(n))+Fr(1,n+1)*sum(Fr(1,i) for i in range(n+1,2*n+2))==Fr(1,n+1) for n in range(0,60))
print("exact identity S(n)=1/(n+1) for 0<=n<60:",ok)
c=8/(3*math.pi**2)
# disk
LAM=28800.0; tot=0.0
for n,s,j in disk_modes(LAM):
    tot+= 16/j**4 if n==0 else 2*8*(n+1)/j**4
print("disk: sum_{lam<=%g} h = %.7f, + tail %.7f = %.7f  (A/pi=1)"%(LAM,tot,c*2*math.pi/math.sqrt(LAM),tot+c*2*math.pi/math.sqrt(LAM)))
# square and 1x2 rectangle
for a,b,K in [(1.0,1.0,600),(1.0,2.0,600)]:
    md=rect_modes(a,b,4*np.pi*K/(a*b)*1.6+200)[:K]
    lam=np.array([l for l,m,n in md]); p=rect_bergman(a,b,110,280,[(m,n) for l,m,n in md])
    LAMc=lam[-1]; tot=(4*p/lam).sum()
    tail=c*2*(a+b)/math.sqrt(LAMc)
    print("rect %gx%g: sum_{j<=%d} h = %.6f, + tail %.6f = %.6f  (A/pi=%.6f)"%(a,b,K,tot,tail,tot+tail,a*b/math.pi))
