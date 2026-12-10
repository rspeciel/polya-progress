"""Exploratory nonnegative Doppler optimization; sampled feasibility is not a theorem.

Imports the preserved October 2 numerical routines without changing them.
Run with Python containing NumPy and SciPy and PYTHONDONTWRITEBYTECODE=1.
"""
import argparse
import ctypes
import json
from pathlib import Path
from fractions import Fraction
import sys
import time

import numpy as np
from scipy.optimize import minimize
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent.parent
OWNER = ROOT / 'research/all-domains/2026-10-02-doppler-frames'
sys.path.insert(0, str(OWNER / 'code'))
from dop import DopplerDual as OriginalDual, hat_eval
from fasteval import FastR as OriginalFastR, interp, interp_mu
from make_cert import grid, to_cert


class FastR(OriginalFastR):
    """Discovery evaluator with stable B B'=s^2 near the s=0 edge."""
    def __call__(self,Q,S):
        R=interp(self.V,self.h,Q)
        for k in self.active:
            kap=self.kap[k];w=self.W[k];aa=np.hypot(kap,S)
            B=aa+kap;Bp=aa-kap
            if kap<0:B=S*S/Bp
            elif kap>0:Bp=S*S/B
            g=lambda r:np.where(r>0,r**3*interp(w,self.h,np.maximum(r,0)),0.)
            R+=(g(Q+B)+np.where(Q<B,g(B-Q),0.))/(2*Q*aa*B)
            R+=np.where(Q>Bp,g(Q-Bp),0.)/(2*Q*aa*Bp)
        return R+interp_mu(self.mu,self.hs,S)*(Q*Q-S*S)-1.


class DopplerDual(OriginalDual):
    def rows(self,Q,S):
        pt=np.arange(len(Q));rr=[];cc=[];vv=[]
        def add(cols,vals):
            keep=vals!=0;rr.append(pt[keep]);cc.append(cols[keep]);vv.append(vals[keep])
        lo,wl,wr=hat_eval(self.qk,Q);add(lo,wl);add(lo+1,wr)
        for k,kap in enumerate(self.kappas):
            aa=np.hypot(kap,S);B=aa+kap;Bp=aa-kap
            if kap<0:B=S*S/Bp
            elif kap>0:Bp=S*S/B
            for arg,mask,den in ((Q+B,np.ones_like(Q,dtype=bool),2*Q*aa*B),(B-Q,Q<B,2*Q*aa*B),(Q-Bp,Q>Bp,2*Q*aa*Bp)):
                arg=np.where(mask,arg,-1.);fac=np.where(mask,np.maximum(arg,0)**3/den,0.)
                lo,wl,wr=hat_eval(self.qk,arg);base=self.nV+k*self.nW
                add(base+lo,fac*wl);add(base+lo+1,fac*wr)
        lo,wl,wr=hat_eval(self.sk,S);last=S>=self.sk[-1]
        lo=np.where(last,len(self.sk)-2,lo);wl=np.where(last,0.,wl);wr=np.where(last,1.,wr)
        fac=Q*Q-S*S;base=self.nV+self.nk*self.nW
        add(base+lo,fac*wl);add(base+lo+1,fac*wr)
        A=sp.csr_matrix((np.concatenate(vv),(np.concatenate(rr),np.concatenate(cc))),shape=(len(Q),self.nvar))
        A.sum_duplicates();return A


class GradientDual(DopplerDual):
    """Adds the already-known Fourier gradient Bessel cap explicitly."""
    def __init__(self,*args,**kwargs):
        super().__init__(*args,**kwargs)
        self.old_nvar=self.nvar
        self.nvar+=self.nV

    def rows(self,Q,S):
        from dop import hat_eval
        A=super().rows(Q,S)
        l,wl,wr=hat_eval(self.qk,Q)
        p=np.arange(len(Q));fac=Q*Q/(S*S)
        B=sp.csr_matrix((np.r_[fac*wl,fac*wr],(np.r_[p,p],np.r_[self.old_nvar+l,self.old_nvar+l+1])),shape=A.shape)
        return A+B

    def cost(self):
        from dop import cost_weights
        c=super().cost();c[self.old_nvar:]=cost_weights(self.qk)
        return c

    def solve(self,Q,S,mu_min=None,verbose=True):
        from scipy.optimize import linprog
        A=self.rows(Q,S);lb=np.zeros(self.nvar);ub=np.full(self.nvar,np.inf)
        lb[self.nV+self.nk*self.nW:self.old_nvar]=-np.inf if mu_min is None else mu_min
        ub[self.nV-1]=0
        for k in range(self.nk):ub[self.nV+(k+1)*self.nW-1]=0
        ub[-1]=0
        t=time.time()
        self.res=linprog(self.cost(),A_ub=-A,b_ub=-np.ones(len(Q)),bounds=np.column_stack([lb,ub]),method='highs')
        self.x=self.res.x
        if verbose:print(' status',self.res.status,'time %.1f'%(time.time()-t),'pts',len(Q),'nnz',A.nnz,'val',self.res.fun,flush=True)
        return self.res.fun


def evaluator(D,x):
    if isinstance(D,GradientDual):
        from fasteval import interp
        F=FastR(D,x[:D.old_nvar]);G=x[D.old_nvar:]
        return lambda q,s:F(q,s)+(q*q/(s*s))*interp(G,D.qk[1]-D.qk[0],q)
    return FastR(D,x)


def native_scalar(D,x,library):
    lib=ctypes.CDLL(library)
    fun=lib.doppler_scalar
    ptr=ctypes.POINTER(ctypes.c_double)
    fun.argtypes=[ctypes.c_double,ctypes.c_double,ptr,ptr,ctypes.c_int,ctypes.c_int,ctypes.c_int,ctypes.c_double,ctypes.c_double,ctypes.c_int]
    fun.restype=ctypes.c_double
    values=np.ascontiguousarray(x,dtype=float);ks=np.ascontiguousarray(D.kappas,dtype=float)
    return lambda q,s:fun(q,s,values.ctypes.data_as(ptr),ks.ctypes.data_as(ptr),D.nk,D.nV,D.nmu,D.qk[1]-D.qk[0],D.sk[1]-D.sk[0],int(isinstance(D,GradientDual)))


def local_points(F, rng, number=50, diverse=False):
    q = np.r_[rng.uniform(1e-4, 2.2, 140000), np.exp(rng.uniform(np.log(1e-5),np.log(.2),60000))]
    s = rng.uniform(.0001,1,len(q))
    s[rng.uniform(size=len(s)) < .04] = 1.
    vals = F(q,s)
    order = np.argsort(vals)
    if diverse:
        chosen=[];seen=set()
        for i in order:
            key=(int(q[i]/.04),int(s[i]/.025))
            if key not in seen:
                seen.add(key);chosen.append(i)
                if len(chosen)==number:break
        idx=np.asarray(chosen)
    else:
        idx = order[:number]
    if hasattr(F,'scalar'):
        fun=lambda z:F.scalar(max(abs(z[0]),1e-7),float(np.clip(abs(z[1]),1e-6,1.)))
    else:
        fun = lambda z: float(F(np.array([max(abs(z[0]),1e-7)]), np.array([np.clip(abs(z[1]),1e-6,1.)]))[0])
    out=[]
    for i in idx:
        res=minimize(fun,[q[i],s[i]],method='Nelder-Mead',options={'xatol':1e-10,'fatol':1e-12,'maxiter':350})
        out.append((res.fun,max(abs(res.x[0]),1e-7),np.clip(abs(res.x[1]),1e-6,1.)))
    return sorted(out)


def main():
    pa=argparse.ArgumentParser()
    pa.add_argument('--name',required=True)
    pa.add_argument('--kmax',type=float,default=4.5)
    pa.add_argument('--kmin',type=float,default=-.75)
    pa.add_argument('--kden',type=int,default=16)
    pa.add_argument('--hden',type=int,default=32)
    pa.add_argument('--rmax',type=float,default=9.)
    pa.add_argument('--rounds',type=int,default=12)
    pa.add_argument('--resume',type=str)
    pa.add_argument('--gradient',action='store_true')
    pa.add_argument('--local',type=int,default=50)
    pa.add_argument('--native',type=str,help='Optional floating-point scalar evaluator library, compiled from fast_scalar.cpp')
    pa.add_argument('--extra-kappas',type=str,default='')
    pa.add_argument('--top-kinks',action='store_true')
    pa.add_argument('--kink-audit',action='store_true',help='Also separate on radial breakpoints at all mu knots')
    pa.add_argument('--diverse',action='store_true',help='Use local-minimum seeds in distinct small q,s cells')
    a=pa.parse_args()
    kf=[(k,a.kden) for k in range(round(a.kmin*a.kden),round(a.kmax*a.kden)+1)]
    if a.extra_kappas:
        all_k=[Fraction(n,d) for n,d in kf]+[Fraction(v) for v in a.extra_kappas.split(',')]
        kf=[(v.numerator,v.denominator) for v in sorted(set(all_k))]
    h=1/a.hden
    klass=GradientDual if a.gradient else DopplerDual
    D=klass([n/d for n,d in kf],np.arange(round(a.rmax/h)+1)*h,np.arange(33)/32)
    Q,S=grid(1/48,1/48,qmax=2.2)
    spec=[]
    for kap in D.kappas:
        v=D.qk**2-2*kap*D.qk
        spec.extend(np.sqrt(v[(v>0)&(v<=1)]))
    spec=np.unique(np.r_[spec,np.arange(1,33)/32])
    qq,ss=np.meshgrid(np.geomspace(1e-5,.12,20),spec,indexing='ij')
    Q=np.r_[Q,qq.ravel()];S=np.r_[S,ss.ravel()]
    qf=np.r_[np.geomspace(1e-6,.04,100),np.arange(1/1024,2.2,1/512)]
    sf=np.r_[np.geomspace(1e-6,1/512,20),np.arange(1/512,1+1e-12,1/256),1.]
    qv,sv=np.meshgrid(qf,sf,indexing='ij');qv=qv.ravel();sv=sv.ravel()
    if a.kink_audit:
        qq=[];ss=[]
        for s in np.arange(1,33)/32:
            for kap in D.kappas:
                aa=np.hypot(kap,s);B=aa+kap;Bp=aa-kap
                if kap<0:B=s*s/Bp
                elif kap>0:Bp=s*s/B
                v=np.r_[D.qk-B,B-D.qk,D.qk+Bp]
                v=v[(v>1e-7)&(v<2.2)]
                qq.extend(v);ss.extend(np.full(len(v),s))
        qv=np.r_[qv,qq];sv=np.r_[sv,ss]
    if a.resume:
        z=np.load(HERE/a.resume);Q=z['Q'];S=z['S']
    if a.top_kinks:
        qnew=[]
        for kap in D.kappas:
            aa=np.hypot(kap,1);B=aa+kap;Bp=aa-kap
            qnew.extend(D.qk-B);qnew.extend(B-D.qk);qnew.extend(D.qk+Bp)
        qnew=np.asarray(qnew);qnew=np.unique(qnew[(qnew>1e-7)&(qnew<2.2)])
        Q=np.r_[Q,qnew];S=np.r_[S,np.ones(len(qnew))]
    rng=np.random.default_rng(20261012)
    history=[]
    print('configuration',vars(a),'variables',D.nvar,'initial points',len(Q),flush=True)
    for it in range(a.rounds):
        t=time.time()
        val=D.solve(Q,S,mu_min=1/3,verbose=True)
        if D.res.status != 0: raise RuntimeError(D.res.message)
        F=evaluator(D,D.x)
        if a.native:F.scalar=native_scalar(D,D.x,a.native)
        rv=F(qv,sv)
        loc=local_points(F,rng,number=a.local,diverse=a.diverse)
        mn=min(float(rv.min()),loc[0][0])
        path=HERE/f'{a.name}_r{it:02d}.json'
        if a.gradient:
            saved=D.x.copy();D.x=saved[:D.old_nvar]
            cert=to_cert(D,kf,h_den=a.hden,path=str(path))
            cert['G']=np.floor(np.maximum(saved[D.old_nvar:],0)*2**30).astype(np.int64).tolist()
            path.write_text(json.dumps(cert));D.x=saved
        else:
            to_cert(D,kf,h_den=a.hden,path=str(path))
        rec={'round':it,'cost':val,'grid_min':float(rv.min()),'local_min':loc[0],
             'sampled_adjusted_coefficient':4*(1+min(mn,0))/val,'points':len(Q),'seconds':time.time()-t,'certificate':path.name}
        history.append(rec)
        print(json.dumps(rec),flush=True)
        (HERE/f'{a.name}_history.json').write_text(json.dumps(history,indent=2))
        act=F(Q,S)<.015
        Q=Q[act];S=S[act]
        idx=np.argsort(rv)[:4500];idx=idx[rv[idx]<-1e-7]
        addq=list(qv[idx]);adds=list(sv[idx])
        for r,q,s in loc:
            if r < -1e-7:
                for dq in (-1e-4,0,1e-4):
                    for ds in (-1e-4,0,1e-4):
                        addq.append(max(q+dq,1e-7));adds.append(np.clip(s+ds,1e-6,1.))
        Q=np.r_[Q,addq];S=np.r_[S,adds]
        pair=np.unique(np.column_stack([Q,S]),axis=0);Q=pair[:,0];S=pair[:,1]
        np.savez_compressed(HERE/f'{a.name}_constraints.npz',Q=Q,S=S)
        if mn > -2e-6:break


if __name__=='__main__':main()
