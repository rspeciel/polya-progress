# Leverage of a hypothetical "shadow principle": off-shell contributions of the low eigenfunctions
# (samples with |q - s_j| > delta) force at least kappa_s times as much weight into the dropped part
# (high eigenfunctions + Bergman projection).  Model: every cap/Bessel row counts off-shell samples with
# weight (1 + kappa_s).
import numpy as np, scipy.sparse as sp
from lp2 import LP
sg = np.unique(np.concatenate([np.linspace(1/16, 1, 16), [0.95, 0.975, 0.99]]))
K = [k/4 for k in range(-10, 11)]
class LPS(LP):
    def setw(self, ks, delta): self.ks=ks; self.delta=delta
    def _interp_matrix(self, Q, C):
        S = np.broadcast_to(self.s[None,:,None], Q.shape)
        C = np.where(np.abs(Q - S) > self.delta, C*(1+self.ks), C)
        return LP._interp_matrix(self, Q, C)
    def add_ordinary(self):
        rows = np.repeat(np.arange(self.nq), self.ns)
        cols = (np.arange(self.ns)[None,:]*self.nq + np.arange(self.nq)[:,None]).ravel()
        S = np.tile(self.s, self.nq); Qv = np.repeat(self.q, self.ns)
        vals = np.where(np.abs(Qv - S) > self.delta, 1+self.ks, 1.0)
        self.blocks.append(sp.csr_matrix((vals,(rows,cols)), shape=(self.nq,self.nv))); self.labels.append(('ord',))
def run(ks, delta, qmax=2.6, h=0.025):
    m = LPS(sg, qmax=qmax, h=h); m.setw(ks, delta); m.add_ordinary()
    for k in K:
        tau=k*k
        if tau==0: m.add_shift(0.0, beta=0.0, c=0.0, rgrid=np.arange(0, qmax+1.0+1e-9, h))
        else: m.add_shift(tau, beta=0.0, c=-k, rgrid=np.arange(0, qmax+np.sqrt(1+tau)+1e-9, h))
    v = m.solve(verbose=False)
    print('kappa_s %.2f delta %.2f  max m/Q %.4f  coef %.4f'%(ks,delta,v,4/v), flush=True)
for delta in [0.2, 0.1]:
    for ks in [0.0, 0.25, 0.5, 1.0]:
        run(ks, delta)
