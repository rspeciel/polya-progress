import numpy as np, scipy.sparse as sp
from fk_test import build
from windens import disk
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
    v = m.solve(verbose=False, extra_ub=(sp.csr_matrix(np.array(rows)), np.array(rhs)))
    print(label, 'max m/Q %.4f'%v, 'coef %.4f'%(4/v), flush=True)
sig=[0.3,0.35,0.4,0.45,0.5,0.55,0.6,0.65,0.7,0.75,0.8,0.85,0.9,0.95,0.975,0.99]
th={s:max(disk(s),1-s*s) for s in sig}
print({s:round(t,3) for s,t in th.items()})
run([(s,th[s]) for s in sig], 'empirical theta, s>=0.3')
run([(s,th[s]) for s in sig if s>=0.5], 'empirical theta, s>=0.5')
run([(s,th[s]+0.05) for s in sig if s>=0.5], 'empirical+0.05, s>=0.5')
run([(s,th[s]+0.1) for s in sig if s>=0.5], 'empirical+0.10, s>=0.5')
