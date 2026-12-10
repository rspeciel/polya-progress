"""
Dual LP for the Doppler-multishift scalar certificate (T=0 family).

For kappa in R (aligned direction), with a=sqrt(kappa^2+s^2), B=a+kappa, B'=a-kappa (B*B'=s^2):
  K_kappa(q,s) = [g(q+B) + g(B-q) 1_{q<B}] / (q B (B+B')) + g(q-B') 1_{q>B'} / (q B' (B+B')),
  g(r) = r^3 W(r).
Certificate:  V(q) + sum_kappa K_kappa(q,s) + mu(s)(q^2-s^2) >= rho  for q>0, 0<s<=1,
cost C = int 2q V + sum int 2r W_kappa ;  bound k/Q <= C/rho.
"""
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog
import time

def hat_eval(knots, x):
    h = knots[1]-knots[0]; n = len(knots)
    t = x/h
    l = np.floor(t).astype(int); fr = t-l
    valid = (x >= 0) & (l < n-1)
    l = np.clip(l, 0, n-2)
    return l, np.where(valid,1-fr,0.0), np.where(valid,fr,0.0)

def cost_weights(knots):
    h = knots[1]-knots[0]
    w = 2*knots*h; w[0] = h*h/3.0
    w[-1] = 2*(knots[-1]*h/2 - h*h/6)
    return w

class DopplerDual:
    def __init__(self, kappas, qk, sk, include_V=True):
        self.kappas = list(kappas); self.qk = qk; self.sk = sk
        self.nV = len(qk); self.nW = len(qk); self.nmu = len(sk); self.nk = len(self.kappas)
        self.nvar = self.nV + self.nk*self.nW + self.nmu

    def rows(self, Q, S):
        """sparse matrix (npt x nvar): row gives LHS value  V + sum K - mu(s)(s^2-q^2) as linear form"""
        npt = len(Q); pt = np.arange(npt)
        rr=[]; cc=[]; vv=[]
        def add(r,c,v):
            m = v!=0; rr.append(r[m]); cc.append(c[m]); vv.append(v[m])
        l,wl,wr = hat_eval(self.qk, Q)
        add(pt,l,wl); add(pt,l+1,wr)
        for k,kap in enumerate(self.kappas):
            base = self.nV + k*self.nW
            a = np.sqrt(kap*kap + S*S); B = a+kap; Bp = a-kap
            den1 = Q*B*(B+Bp); den2 = Q*Bp*(B+Bp)
            for (arg, mask, den) in ((Q+B, np.ones_like(Q,bool), den1),
                                     (B-Q, Q<B, den1),
                                     (Q-Bp, Q>Bp, den2)):
                argc = np.where(mask, arg, -1.0)
                coef = np.where(mask, np.maximum(argc,0)**3/den, 0.0)
                l,wl,wr = hat_eval(self.qk, argc)
                add(pt, base+l, coef*wl); add(pt, base+l+1, coef*wr)
        base = self.nV + self.nk*self.nW
        l,wl,wr = hat_eval(self.sk, S)
        last = (S >= self.sk[-1])
        l = np.where(last, len(self.sk)-2, l); wl = np.where(last,0.0,wl); wr = np.where(last,1.0,wr)
        fac = -(S*S - Q*Q)
        add(pt, base+l, fac*wl); add(pt, base+l+1, fac*wr)
        A = sp.csr_matrix((np.concatenate(vv),(np.concatenate(rr),np.concatenate(cc))), shape=(npt,self.nvar))
        A.sum_duplicates()
        return A

    def cost(self):
        cw = cost_weights(self.qk)
        c = np.zeros(self.nvar); c[:self.nV] = cw
        for k in range(self.nk): c[self.nV+k*self.nW:self.nV+(k+1)*self.nW] = cw
        return c

    def solve(self, Q, S, mu_min=None, verbose=True):
        A = self.rows(Q,S)
        c = self.cost()
        lb = np.zeros(self.nvar); ub = np.full(self.nvar, np.inf)
        lb[self.nV+self.nk*self.nW:] = -np.inf if mu_min is None else mu_min
        ub[self.nV-1] = 0
        for k in range(self.nk): ub[self.nV+(k+1)*self.nW-1] = 0
        t=time.time()
        res = linprog(c, A_ub=-A, b_ub=-np.ones(A.shape[0]), bounds=np.column_stack([lb,ub]), method='highs')
        if verbose: print('  status',res.status,'time %.1f'%(time.time()-t),'pts',A.shape[0],'nnz',A.nnz,'val',res.fun, flush=True)
        self.res = res; self.x = res.x
        return res.fun

    def evalR(self, x, Q, S):
        A = self.rows(Q,S)
        return A@x - 1.0
