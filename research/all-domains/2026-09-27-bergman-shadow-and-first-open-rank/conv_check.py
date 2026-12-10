import numpy as np
from bergman_rect import rect_bergman, rect_modes
a,b,K=1.0,1.0,300
md=rect_modes(a,b,4*np.pi*K*1.6+200)[:K]
lam=np.array([l for l,m,n in md])
for N,M in [(90,240),(150,320)]:
    p=rect_bergman(a,b,N,M,[(m,n) for l,m,n in md])
    h=4*p/lam
    print(N, "cut300=%.7f  p[250:255]="%h.sum(), np.round(p[250:255],6),flush=True)
