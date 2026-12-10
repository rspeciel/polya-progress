# LP leverage of the weighted shadow principle on the ordinary Bessel rows:
#   sum_j f_j(q) (1 + kappa_nu W_j(q)) <= 1,  W_j(q) = ((s_j^2-q^2)/(s_j^2+nu))^2
import numpy as np, scipy.sparse as sp
from fk_test import build
sg = np.unique(np.concatenate([np.linspace(1/16, 1, 16), [0.95, 0.975, 0.99]]))
K = [k/4 for k in range(-10, 11)]
def run(pairs, label):
    m = build(sg, K); ns, nq, nv = m.ns, m.nq, m.nv
    rows=[]
    for nu, kap in pairs:
        R = sp.lil_matrix((nq, nv))
        for i in range(ns):
            W = ((sg[i]**2 - m.q**2)/(sg[i]**2 + nu))**2
            for l in range(nq): R[l, i*nq+l] = 1 + kap*W[l]
        rows.append(R.tocsr())
    v = m.solve(verbose=False, extra_ub=(sp.vstack(rows).tocsr(), np.ones(nq*len(pairs))) if rows else None)
    print(label, 'max m/Q %.4f coef %.4f'%(v, 4/v), flush=True)
run([], 'none')
run([(0.25,0.648)], 'nu=0.25 kappa=0.648')
run([(1.0,1.454)], 'nu=1 kappa=1.454')
run([(0.25,0.648),(1.0,1.454)], 'both')
