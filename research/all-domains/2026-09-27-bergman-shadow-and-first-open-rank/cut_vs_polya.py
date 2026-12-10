import numpy as np, sys
from bergman_rect import rect_bergman, rect_modes
a,b,K=float(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3])
A=a*b
md=rect_modes(a,b,4*np.pi*K/A*1.6+200)[:K+10]
lam=np.array([l for l,m,n in md]); p=rect_bergman(a,b,90,240,[(m,n) for l,m,n in md])
h=4*p/lam; cs=np.cumsum(h)
neg=[]
for k in range(1,K+1):
    if abs(lam[k]-lam[k-1])<1e-9*lam[k]: continue   # skip cuts splitting a degenerate eigenspace
    d=cs[k-1]-4*k/lam[k-1]
    if d<0: neg.append((k,d,A*lam[k-1]/(4*np.pi*k)))
print(f"{a}x{b}: non-split k<= {K} with cut<4k/lambda_k: {len(neg)}")
for x in neg[:12]: print("  k=%d  cut-4k/L=%.3e  (Polya t=%.4f)"%x)
