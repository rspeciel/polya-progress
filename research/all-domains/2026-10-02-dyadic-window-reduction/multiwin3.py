import numpy as np, scipy.sparse as sp, sys
from fk_test import build
import windens2 as W
sg = np.unique(np.concatenate([np.linspace(1/16, 1, 16), [0.95, 0.975, 0.99]]))
K = [k/4 for k in range(-10, 11)]
def theta_emp(s):
    return max(W.dens(v[0],v[1],s) for v in W.shapes.values())
def run(windows, label):
    m = build(sg, K); ns, nq, nv = m.ns, m.nq, m.nv
    rows=[]; rhs=[]
    for smin, th in windows:
        row = np.zeros(nv)
        for i in range(ns):
            if sg[i] >= smin - 1e-12: row[i*nq:(i+1)*nq] = m.w1
        rows.append(row); rhs.append(th)
    v = m.solve(verbose=False, extra_ub=(sp.csr_matrix(np.array(rows)), np.array(rhs)))
    print(label, 'max m/Q %.4f'%v, 'coef %.4f'%(4/v), flush=True); return 4/v
sig=[0.5,0.55,0.6,0.65,0.7,0.75,0.8,0.85,0.9,0.95,0.975,0.99]
th={s:max(theta_emp(s),1-s*s) for s in sig}
print({s:round(t,4) for s,t in th.items()}, flush=True)
if __name__=="__main__":
 for eps in [0.0,0.04,0.06,0.08]:
    run([(s,th[s]+eps) for s in sig], 'all windows s>=0.5, slack %.2f'%eps)
 for sub in [[0.5,0.7,0.9],[0.5,0.6,0.7,0.8,0.9],[0.6,0.7,0.8,0.9]]:
    run([(s,th[s]+0.04) for s in sub], 'windows %s slack 0.04'%sub)
