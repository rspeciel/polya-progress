#!/usr/bin/env python3
"""Diagnostic optimization: old Doppler weights, new V, G and mu.

G is the direct gradient cap. Sampled feasibility is NOT a certificate.
The saved dyadic witness requires a separate continuum verification.
"""
import json
from pathlib import Path
import sys
import time
import hashlib

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
OWNER = HERE.parents[1]/"2026-10-02-doppler-frames"
sys.path.insert(0, str(OWNER/"code"))
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog, minimize
from dop import DopplerDual, hat_eval, cost_weights
from fasteval import FastR, interp, interp_mu


def main():
    source = json.loads((OWNER/"certificate/doppler_certificate.json").read_text())
    scale = 2**source["scale"]
    n = len(source["V"])
    nm = len(source["mu"])
    knots = np.arange(n)/32
    sk = np.arange(nm)/32
    kappas = [a/b for a,b in source["kappas"]]
    V = np.array(source["V"])/scale
    W = np.array(source["W"])/scale
    mu = np.array(source["mu"])/scale
    D = DopplerDual(kappas, knots, sk)
    def kernel(q,s):
        value=np.zeros_like(q)
        for kp,w in zip(kappas,W):
            if not np.any(w):
                continue
            a=np.sqrt(kp*kp+s*s)
            b=a+kp if kp>=0 else s*s/(a-kp)
            bp=a-kp if kp<=0 else s*s/(a+kp)
            def g(x):
                x=np.maximum(x,0)
                return x*x*x*interp(w,1/32,x)
            value+=(g(q+b)+g(b-q))/(2*q*a*b)+g(q-bp)/(2*q*a*bp)
        return value

    def rows(q,s):
        p=np.arange(len(q))
        l,a,b=hat_eval(knots,q)
        t,c,e=hat_eval(sk,s)
        t=np.where(s>=1,nm-2,t)
        c=np.where(s>=1,0,c)
        e=np.where(s>=1,1,e)
        factor=q*q/(s*s)
        moment=q*q-s*s
        return sp.csr_matrix((np.concatenate([a,b,a*factor,b*factor,c*moment,e*moment]),
            (np.tile(p,6),np.concatenate([l,l+1,n+l,n+l+1,2*n+t,2*n+t+1]))),shape=(len(q),2*n+nm))

    qv=np.unique(np.r_[np.geomspace(1e-5,1/32,64),np.arange(1,1025)/512])
    sv=np.unique(np.r_[np.geomspace(1e-6,1/256,32),np.arange(1,513)/512])
    q,s=np.meshgrid(qv,sv,indexing="ij")
    q,s=q.ravel(),s.ravel()
    rhs=1-kernel(q,s)
    cw=cost_weights(knots)
    objective=np.r_[cw,cw,np.zeros(nm)]
    lower=np.r_[np.zeros(2*n),np.full(nm,1/3)]
    upper=np.full(2*n+nm,np.inf)
    upper[n-1]=upper[2*n-1]=0
    warm_path=HERE/"unstable_gradient_candidate.json"
    warm=json.loads(warm_path.read_text()) if warm_path.exists() else source
    y=np.r_[np.array(warm["V"])/scale,np.array(warm.get("G",[0]*n))/scale,np.array(warm["mu"])/scale]
    print(json.dumps({"arithmetic":"stable BBprime=squared-s floating diagnostic", "source_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),"warm_start":warm_path.name if warm_path.exists() else None}),flush=True)
    active=np.flatnonzero(rows(q,s)@y-rhs<0.01)
    history=[]
    for iteration in range(12):
        started=time.monotonic()
        result=linprog(objective,A_ub=-rows(q[active],s[active]),b_ub=-rhs[active],
                       bounds=np.c_[lower,upper],method="highs")
        assert result.success,result.message
        y=result.x
        slack=rows(q,s)@y-rhs
        def residual(z):
            q0,s0=float(z[0]),float(z[1])
            if not (1e-7<=q0<=2.0 and 1e-7<=s0<=1):
                return 1e6
            qa,sa=np.array([q0]),np.array([s0])
            return float((rows(qa,sa)@y+kernel(qa,sa)-1)[0])
        indices=np.argsort(slack)[:48]
        local=[]
        for idx in indices:
            z=minimize(residual,[q[idx],s[idx]],method="Nelder-Mead",
                       options={"maxiter":300,"xatol":1e-10,"fatol":1e-12})
            local.append((z.fun,*z.x))
        local.sort()
        total=float(result.fun+sum(cw@w for w in W))
        item={"iteration":iteration,"cost":total,"gradient_cost":float(cw@y[n:2*n]),
              "grid_min":float(slack.min()),"local_min":float(local[0][0]),
              "local_point":list(local[0][1:]),"active_rows":len(active),
              "elapsed_seconds":time.monotonic()-started}
        history.append(item)
        print(json.dumps(item),flush=True)
        data=dict(source)
        data["V"]=[int(x) for x in np.floor(np.maximum(y[:n],0)*scale)]
        data["G"]=[int(x) for x in np.floor(np.maximum(y[n:2*n],0)*scale)]
        data["mu"]=[int(x) for x in np.rint(y[2*n:]*scale)]
        data["V"][-1]=data["G"][-1]=0
        (HERE/"gradient_candidate.json").write_text(json.dumps(data)+"\n")
        (HERE/"gradient_search_history.json").write_text(json.dumps(history,indent=2)+"\n")
        if min(slack.min(),local[0][0])>-2e-6:
            break
        new=np.flatnonzero(slack<1e-7)
        active=np.union1d(active,new)
        added=[]
        for value,qa,sa in local:
            if value<-1e-7:
                for dq in [-1e-4,0,1e-4]:
                    for ds in [-1e-4,0,1e-4]:
                        added.append((np.clip(qa+dq,1e-7,2),np.clip(sa+ds,1e-7,1)))
        if added:
            qa,sa=np.array(added).T
            start=len(q)
            q=np.r_[q,qa];s=np.r_[s,sa];rhs=np.r_[rhs,1-kernel(qa,sa)]
            active=np.r_[active,np.arange(start,len(q))]


if __name__=="__main__":
    main()
