"""Sampled V,mu optimization with new Doppler weights fixed; no certification."""
import argparse
import json
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog

from optimize import HERE, evaluator, hat_eval, local_points, native_scalar, to_cert
from check_candidate import load


def rows(D,Q,S):
    n=len(Q);pt=np.arange(n)
    lo,wl,wr=hat_eval(D.qk,Q)
    r=[pt,pt];c=[lo,lo+1];v=[wl,wr]
    lo,wl,wr=hat_eval(D.sk,S);last=S>=1
    lo=np.where(last,len(D.sk)-2,lo);wl=np.where(last,0,wl);wr=np.where(last,1,wr)
    f=Q*Q-S*S
    r.extend([pt,pt]);c.extend([D.nV+lo,D.nV+lo+1]);v.extend([f*wl,f*wr])
    return sp.csr_matrix((np.concatenate(v),(np.concatenate(r),np.concatenate(c))),shape=(n,D.nV+D.nmu))


def main():
    pa=argparse.ArgumentParser();pa.add_argument('certificate');pa.add_argument('--name',required=True)
    pa.add_argument('--constraints',required=True);pa.add_argument('--rounds',type=int,default=5);pa.add_argument('--native',required=True)
    a=pa.parse_args();d,D,x,oldcost=load(a.certificate)
    if 'G' in d:raise ValueError('This bounded polisher is for ordinary positive Doppler witnesses')
    idx=np.r_[np.arange(D.nV),np.arange(D.nV+D.nk*D.nW,D.nvar)]
    fixed=x.copy();fixed[idx]=0;K=evaluator(D,fixed)
    z=np.load(HERE/a.constraints);Q=z['Q'];S=z['S']
    # Include the independently discovered valleys, when present.
    receipt=Path(a.certificate).with_suffix('.sampled-check.json')
    if receipt.exists():
        loc=json.loads(receipt.read_text())['local_minima']
        Q=np.r_[Q,[r[1] for r in loc]];S=np.r_[S,[r[2] for r in loc]]
    q=np.r_[np.geomspace(1e-7,.04,100),np.arange(1/2048,2.2,1/1024)]
    s=np.r_[np.geomspace(1e-6,1/512,20),np.arange(1/512,1.001,1/256),1]
    qv,sv=np.meshgrid(q,s,indexing='ij');qv=qv.ravel();sv=sv.ravel()
    qa=[];sa=[]
    for s0 in np.arange(1,33)/32:
        for k in D.kappas:
            aa=np.hypot(k,s0);B=aa+k;Bp=aa-k
            if k<0:B=s0*s0/Bp
            elif k>0:Bp=s0*s0/B
            u=np.r_[D.qk-B,B-D.qk,D.qk+Bp];u=u[(u>1e-7)&(u<2.2)]
            qa.extend(u);sa.extend(np.full(len(u),s0))
    qv=np.r_[qv,qa];sv=np.r_[sv,sa]
    Av=rows(D,qv,sv);Kv=K(qv,sv)+1
    c=D.cost()[idx];const=float(D.cost()@fixed)
    lb=np.r_[np.zeros(D.nV),np.full(D.nmu,1/3)];ub=np.full(len(idx),np.inf);ub[D.nV-1]=0
    history=[];rng=np.random.default_rng(20261014)
    for it in range(a.rounds):
        t=time.time();A=rows(D,Q,S)
        # K() returns the fixed-kernel sum minus one: -A y <= K().
        res=linprog(c,A_ub=-A,b_ub=K(Q,S),bounds=np.column_stack([lb,ub]),method='highs')
        if res.status:raise RuntimeError(res.message)
        x=fixed.copy();x[idx]=res.x;F=evaluator(D,x);F.scalar=native_scalar(D,x,a.native)
        rv=Av@res.x+Kv-1
        loc=local_points(F,rng,number=100,diverse=True);mn=min(float(rv.min()),loc[0][0])
        D.x=x;dest=HERE/f'{a.name}_r{it:02d}.json';to_cert(D,d['kappas'],h_den=d['h_den'],path=str(dest))
        val=float(res.fun+const)
        rec={'round':it,'cost':val,'grid_min':float(rv.min()),'local_min':loc[0],
             'sampled_adjusted_coefficient':4*(1+min(mn,0))/val,'points':len(Q),'seconds':time.time()-t,'certificate':dest.name}
        history.append(rec);print(json.dumps(rec),flush=True);(HERE/f'{a.name}_history.json').write_text(json.dumps(history,indent=2))
        active=(A@res.x+(K(Q,S)+1)-1)<.01;Q=Q[active];S=S[active]
        bad=np.argsort(rv)[:4000];bad=bad[rv[bad]<-1e-7]
        Q=np.r_[Q,qv[bad],[p[1] for p in loc if p[0]<-1e-7]]
        S=np.r_[S,sv[bad],[p[2] for p in loc if p[0]<-1e-7]]
        pts=np.unique(np.column_stack([Q,S]),axis=0);Q=pts[:,0];S=pts[:,1]
        np.savez_compressed(HERE/f'{a.name}_constraints.npz',Q=Q,S=S)
        if mn> -3e-6:break


if __name__=='__main__':main()
