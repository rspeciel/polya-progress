# Leverage test: what would a Payne-Rayner-type constraint on the top cluster buy?
# PR for a positive eigenfunction u with eigenvalue lam: (int u)^2 >= (4 pi/lam) int u^2,
# i.e. in LP units f(0) >= mass / s^2.
import numpy as np, scipy.sparse as sp, sys
from fk_test import build
sg = np.unique(np.concatenate([np.linspace(1/16, 1, 16), [0.95, 0.975, 0.99]]))
K = [k/4 for k in range(-10, 11)]
def run(mode, sigma, delta=0.0):
    m = build(sg, K); ns, nq, nv = m.ns, m.nq, m.nv
    rows=[]
    if mode=='slice':      # every slice with s>=sigma is positive-like
        for i in range(ns):
            if sg[i] >= sigma-1e-12:
                r=np.zeros(nv); r[i*nq:(i+1)*nq] = m.w1/sg[i]**2; r[i*nq] -= 1.0; rows.append(r)
    else:                  # aggregated cluster PR, off-shell part only
        r=np.zeros(nv)
        for i in range(ns):
            if sg[i] >= sigma-1e-12:
                w = m.w1/sg[i]**2
                if delta>0: w = w*(np.abs(m.q-sg[i])>=delta)
                r[i*nq:(i+1)*nq] += w; r[i*nq] -= 1.0
        rows.append(r)
    v = m.solve(verbose=False, extra_ub=(sp.csr_matrix(np.array(rows)), np.zeros(len(rows))))
    print(mode,'sigma',sigma,'delta',delta,'max m/Q %.4f'%v,'coef %.4f'%(4/v), flush=True)
for sigma in [0.9,0.75,0.5]:
    run('slice',sigma)
    run('cluster',sigma)
for delta in [0.1,0.2,0.3]:
    run('cluster',0.5,delta)
