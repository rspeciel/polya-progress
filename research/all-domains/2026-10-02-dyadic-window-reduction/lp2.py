"""
Vectorized scalar LP relaxation (primal) for multishift-type Polya bounds.
Units E=1.  Variables F[i,l]>=0 (ratio s_i, radius q_l), piecewise linear in q.
maximize sum_i int 2q F_i  s.t. second moments, Bessel cap, and shift families.
"""
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog
import time

def hat_weights(q):
    h = q[1]-q[0]
    w1 = 2*q*h; w3 = 2*(h*q**3 + q*h**3/2.0)
    w1[0] = h*h/3.0; w3[0] = h**4/10.0
    return w1, w3

class LP:
    def __init__(self, sgrid, qmax=2.6, h=0.025):
        self.s = np.asarray(sgrid, float)
        self.q = np.arange(0, qmax+1e-12, h); self.h=h
        self.qmax=self.q[-1]; self.ns=len(self.s); self.nq=len(self.q)
        self.nv=self.ns*self.nq
        self.blocks=[]  # sparse matrices for <= 1 rows
        self.labels=[]
        self.w1,self.w3 = hat_weights(self.q)

    def _interp_matrix(self, Q, C):
        """Q, C arrays of shape (R, ns, K): value C * F_i(Q).  returns sparse (R, nv)"""
        R = Q.shape[0]
        x = Q/self.h
        l = np.floor(x).astype(int); fr = x-l
        valid = (Q < self.qmax) & (C != 0)
        rows = np.broadcast_to(np.arange(R)[:,None,None], Q.shape)
        ii = np.broadcast_to(np.arange(self.ns)[None,:,None], Q.shape)
        r_all=[]; c_all=[]; v_all=[]
        for off, wt in ((0, 1-fr), (1, fr)):
            ll = l+off
            m = valid & (wt>1e-15) & (ll < self.nq)
            r_all.append(rows[m]); c_all.append(ii[m]*self.nq+ll[m]); v_all.append((C*wt)[m])
        r_all=np.concatenate(r_all); c_all=np.concatenate(c_all); v_all=np.concatenate(v_all)
        M = sp.csr_matrix((v_all,(r_all,c_all)), shape=(R,self.nv))
        M.sum_duplicates()
        return M

    def add_ordinary(self):
        rows = np.repeat(np.arange(self.nq), self.ns)
        cols = (np.arange(self.ns)[None,:]*self.nq + np.arange(self.nq)[:,None]).ravel()
        M = sp.csr_matrix((np.ones(len(rows)),(rows,cols)), shape=(self.nq,self.nv))
        self.blocks.append(M); self.labels.append(('ord',))

    def add_shift(self, tau, beta=0.0, c=0.0, rgrid=None):
        a = np.sqrt(self.s**2+tau)           # (ns,)
        if rgrid is None:
            rgrid = np.arange(0, self.qmax+a.max()+1e-9, self.h/2)
        r = rgrid[:,None,None]
        cb = np.cos(beta)
        sig = np.array([1.0,-1.0])[None,None,:]
        A = a[None,:,None]
        Q = np.sqrt(np.maximum(r*r + A*A - 2*sig*r*A*cb, 0.0))
        num = (r*r + tau - 2*r*c*cb)
        num = np.maximum(num, 0.0)
        C = num/(2*A*(A-sig*c))
        C = np.broadcast_to(C, Q.shape)
        M = self._interp_matrix(Q, C)
        keep = np.asarray(M.getnnz(axis=1)>0).ravel()
        self.blocks.append(M[keep]); self.labels.append(('shift',tau,beta,c))

    def add_rows(self, M, label):
        self.blocks.append(sp.csr_matrix(M)); self.labels.append(label)

    def solve(self, verbose=True, extra_ub=None, extra_eq=None, sfix=None):
        ns,nq,nv=self.ns,self.nq,self.nv
        cobj = -np.tile(self.w1, ns)
        Aub = sp.vstack(self.blocks).tocsr()
        bub = np.ones(Aub.shape[0])
        Aeq = sp.lil_matrix((ns,nv))
        for i in range(ns):
            Aeq[i, i*nq:(i+1)*nq] = self.w3 - self.s[i]**2*self.w1
        Aeq = Aeq.tocsr(); beq=np.zeros(ns)
        if extra_eq is not None:
            Aeq = sp.vstack([Aeq, extra_eq[0]]).tocsr(); beq=np.concatenate([beq, extra_eq[1]])
        if extra_ub is not None:
            Aub = sp.vstack([Aub, extra_ub[0]]).tocsr(); bub=np.concatenate([bub, extra_ub[1]])
        ub = np.full(nv, np.inf); ub[nq-1::nq]=0.0
        bounds = np.column_stack([np.zeros(nv), ub])
        t=time.time()
        res = linprog(cobj, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq, bounds=bounds, method='highs')
        if verbose:
            print('  status',res.status,'time %.1f'%(time.time()-t),'rows',Aub.shape[0],'nnz',Aub.nnz, flush=True)
        self.res=res
        if res.status==0:
            self.F=res.x.reshape(ns,nq); self.masses=self.F@self.w1
            return -res.fun
        return None
