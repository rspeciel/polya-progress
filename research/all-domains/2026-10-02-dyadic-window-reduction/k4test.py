# Small-k test: does frames + Faber-Krahn + Krahn-Szego (+ Payne-Rayner for u_1) push lambda_4 |Omega| above 38.54?
# Normalise |Omega|=1, E=lambda_4, Q=E/(4 pi).  Feasible configuration needs total mass 4/Q.
import numpy as np, scipy.sparse as sp
from fk_test import build
j0=2.404825557695773; FK=np.pi*j0**2; KS=2*FK
K=[k/4 for k in range(-10,11)]
def test(E, use_pr=True):
    Q=E/(4*np.pi); sFK=np.sqrt(FK/E); sKS=np.sqrt(min(KS/E,1.0))
    sg=np.unique(np.concatenate([np.linspace(sFK,1,14),[sKS,0.95,0.975,0.99,1.0]]))
    sg=sg[sg>=sFK-1e-12]
    m=build(sg,K); ns,nq,nv=m.ns,m.nq,m.nv
    rows=[];rhs=[]
    low=[i for i in range(ns) if sg[i]<sKS-1e-12]
    r=np.zeros(nv)
    for i in low: r[i*nq:(i+1)*nq]=m.w1
    if low: rows.append(r); rhs.append(1/Q)          # only u_1 can sit below the KS threshold
    if use_pr:
        for i in low:                                   # u_1 >= 0: f(0) >= mass/s^2 and f(q) <= f(0)
            r=np.zeros(nv); r[i*nq:(i+1)*nq]=m.w1/sg[i]**2; r[i*nq]-=1; rows.append(r); rhs.append(0)
            for l in range(1,nq):
                r=np.zeros(nv); r[i*nq+l]=1; r[i*nq]=-1; rows.append(r); rhs.append(0)
    v=m.solve(verbose=False, extra_ub=(sp.csr_matrix(np.array(rows)),np.array(rhs)) if rows else None)
    print('E=%.2f Q=%.3f  max m/Q=%.4f  max count=%.3f  (need 4 to be feasible)  pr=%s'%(E,Q,v,v*Q,use_pr),flush=True)
for E in [38.54,40,42,44]:
    test(E, use_pr=False); test(E, use_pr=True)
