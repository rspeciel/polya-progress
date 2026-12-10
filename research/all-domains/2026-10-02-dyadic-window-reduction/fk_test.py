"""
Decisive diagnostic: how much would an isoperimetric (Faber-Krahn-type) bound on the flat top
cluster improve the Doppler scalar LP?
Primal LP (lp2) with the Doppler caps (T=0, kappa in (1/8)Z, |kappa|<=2.5) plus either
  (a) a mass cap  m(s=1) <= theta, or
  (b) a profile cap F_{s=1}(q) <= theta for all q.
"""
import numpy as np, sys
import scipy.sparse as sp
from lp2 import LP

def build(sg, kappas, qmax=2.6, h=0.025):
    m = LP(sg, qmax=qmax, h=h); m.add_ordinary()
    for k in kappas:
        tau = k*k
        if tau == 0:
            m.add_shift(0.0, beta=0.0, c=0.0, rgrid=np.arange(0, qmax+1.0+1e-9, h))
        else:
            # Doppler (T=0) family with parameter kappa  <->  (tau=kappa^2, c=-kappa)
            m.add_shift(tau, beta=0.0, c=-k, rgrid=np.arange(0, qmax+np.sqrt(1+tau)+1e-9, h))
    return m

if __name__ == "__main__":
    sg = np.linspace(1/12, 1, 12)
    K = [k/4 for k in range(-10, 11)]
    mode = sys.argv[1] if len(sys.argv) > 1 else 'mass'
    for theta in [None, 0.9, 0.69, 0.5, 0.3]:
        m = build(sg, K)
        ns, nq, nv = m.ns, m.nq, m.nv
        extra = None
        if theta is not None:
            if mode == 'mass':
                row = np.zeros(nv); row[(ns-1)*nq:ns*nq] = m.w1
                extra = (sp.csr_matrix(row[None,:]), np.array([theta]))
            elif mode == 'window':
                row = np.zeros(nv)
                for i in range(ns):
                    if sg[i] >= 0.75: row[i*nq:(i+1)*nq] = m.w1
                extra = (sp.csr_matrix(row[None,:]), np.array([theta]))
            else:
                R = sp.lil_matrix((nq, nv))
                for l in range(nq): R[l, (ns-1)*nq+l] = 1.0
                extra = (R.tocsr(), np.full(nq, theta))
        v = m.solve(verbose=False, extra_ub=extra)
        print(mode, 'theta', theta, 'max m/Q %.4f'%v, 'coef %.4f'%(4/v), 'masses', np.round(m.masses,3), flush=True)
