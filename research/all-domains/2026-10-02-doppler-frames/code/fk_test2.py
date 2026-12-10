import numpy as np, sys
import scipy.sparse as sp
from fk_test import build
sg = np.unique(np.concatenate([np.linspace(1/16, 1, 16), [0.95, 0.975, 0.99]]))
K = [k/4 for k in range(-10, 11)]
for smin in [0.95, 0.9, 0.8]:
    for theta in [0.69]:
        m = build(sg, K)
        ns, nq, nv = m.ns, m.nq, m.nv
        row = np.zeros(nv)
        for i in range(ns):
            if sg[i] >= smin - 1e-12: row[i*nq:(i+1)*nq] = m.w1
        v = m.solve(verbose=False, extra_ub=(sp.csr_matrix(row[None,:]), np.array([theta])))
        print('window s>=%.3f'%smin, 'theta', theta, 'max m/Q %.4f'%v, 'coef %.4f'%(4/v), flush=True)
