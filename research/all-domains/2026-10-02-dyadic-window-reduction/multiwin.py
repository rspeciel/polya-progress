# What would perfect "window Faber-Krahn" information buy in the Doppler scalar LP?
# Adds, for several sigma, the hypothetical caps  sum_{s_i>=sigma} mass_i <= theta(sigma).
import numpy as np, sys
import scipy.sparse as sp
from fk_test import build
j0 = 2.404825557695773; fk = 4/j0**2
sg = np.unique(np.concatenate([np.linspace(1/16, 1, 16), [0.95, 0.975, 0.99]]))
K = [k/4 for k in range(-10, 11)]
def run(windows, label):
    m = build(sg, K); ns, nq, nv = m.ns, m.nq, m.nv
    rows=[]; rhs=[]
    for smin, th in windows:
        row = np.zeros(nv)
        for i in range(ns):
            if sg[i] >= smin - 1e-12: row[i*nq:(i+1)*nq] = m.w1
        rows.append(row); rhs.append(th)
    ex = (sp.csr_matrix(np.array(rows)), np.array(rhs)) if rows else None
    v = m.solve(verbose=False, extra_ub=ex)
    print(label, 'max m/Q %.4f'%v, 'coef %.4f'%(4/v), 'masses', np.round(m.masses,3), flush=True)
sig = [0.5,0.55,0.6,0.65,0.7,0.75,0.8,0.85,0.9,0.95,0.975,0.99]
run([], 'none')
run([(s, max(fk, 1-s*s)) for s in sig], 'true-ish theta=max(fk,1-s^2), s>=0.5')
run([(s, max(fk, 1-s*s)) for s in sig if s>=0.75], 'same, s>=0.75 only')
run([(s, 1.0) for s in sig], 'theta=1 all windows s>=0.5')
