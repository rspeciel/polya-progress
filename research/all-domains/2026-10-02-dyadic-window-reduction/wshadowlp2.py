import numpy as np, scipy.sparse as sp
from fk_test import build
sg = np.unique(np.concatenate([np.linspace(1/16, 1, 16), [0.95, 0.975, 0.99]]))
K = [k/4 for k in range(-10, 11)]
def run(nus, scale, label):
    m = build(sg, K); ns, nq, nv = m.ns, m.nq, m.nv
    rows=[]
    for nu in nus:
        qk, kk = np.load('kappa_nu%g.npy'%nu)
        kap = scale*np.interp(m.q, qk, kk)          # q-dependent constant (disk minimum), times a safety scale
        R = sp.lil_matrix((nq, nv))
        for i in range(ns):
            W = ((sg[i]**2 - m.q**2)/(sg[i]**2 + nu))**2
            for l in range(nq): R[l, i*nq+l] = 1 + kap[l]*W[l]
        rows.append(R.tocsr())
    v = m.solve(verbose=False, extra_ub=(sp.vstack(rows).tocsr(), np.ones(nq*len(nus))))
    print(label, 'max m/Q %.4f coef %.4f'%(v, 4/v), flush=True)
run([0.25], 1.0, 'nu=0.25, kappa(q) disk')
run([1.0], 1.0, 'nu=1, kappa(q) disk')
run([0.25, 1.0], 1.0, 'both, kappa(q) disk')
run([0.25, 1.0], 0.5, 'both, half of disk kappa(q)')
