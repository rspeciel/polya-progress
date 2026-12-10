#!/usr/bin/env python3
"""Floating point diagnostic of exact rank-threshold common-phase criterion."""
import json, math, time
from pathlib import Path
import numpy as np
from scipy.special import jv, yv, jn_zeros
HERE=Path(__file__).resolve().parent

def root_catalog(kmax):
    roots=[]
    for m in range(math.ceil(kmax)+1):
        z=jn_zeros(m,math.ceil(kmax/math.pi)+2)
        roots.extend(np.repeat(z[z<=kmax],1 if m==0 else 2))
    return np.sort(roots)

def test(j,k,roots):
    mu=math.sqrt(k*k-4*j)
    D=int(np.searchsorted(roots,k,side='right')-np.searchsorted(roots,mu,side='right'))
    if D<j:
        return D,None,D
    mm=math.ceil(k)+24
    m=np.arange(mm+1)
    with np.errstate(divide='ignore',invalid='ignore',over='ignore'):
        o=yv(m,k)/jv(m,k);i=yv(m,mu)/jv(m,mu)
    # Each order has weight one at m=0, weight two otherwise.
    # Sort thresholds with signed changes in Q_inner-Q_outer.
    w=np.r_[1,np.full(mm,2)]
    vals=np.r_[o,i]; changes=np.r_[w,-w]
    finite=np.isfinite(vals)
    p=np.argsort(vals[finite],kind='stable')
    vv=vals[finite][p]; cc=changes[finite][p]
    # Ignore extremely negative tails; paired tails cannot give positive gain.
    starts=np.r_[True,vv[1:]!=vv[:-1]]
    z=np.add.reduceat(cc,np.flatnonzero(starts));v=vv[starts]
    initial=int(w[np.isfinite(i)].sum()-w[np.isfinite(o)].sum())
    g=initial+np.cumsum(z)
    idx=int(np.argmax(g));gain=max(0,int(g[idx]))
    a=float((v[idx]+v[idx+1])/2) if idx+1<len(v) else float(v[idx]+1)
    return D-gain,a,D

def run(cap=128,samples=501):
    tic=time.time();kmax=2*(cap+1)*math.sqrt(cap/(2*cap+1))
    roots=root_catalog(kmax)
    failures=[];tight=[];minimum=10**9;tests=0
    for j in range(4,cap+1):
        lo=2*math.sqrt(j);hi=2*(j+1)*math.sqrt(j/(2*j+1))
        # Sample uniformly in frequency, including exponentially close to both ends.
        ss=np.unique(np.r_[np.linspace(0,1,samples)[1:-1],10.**(-np.arange(2,10)),1-10.**(-np.arange(2,10))])
        worst=-10**9
        for s in ss:
            k=lo+s*(hi-lo);q,a,D=test(j,k,roots);tests+=1
            margin=j-q;minimum=min(minimum,margin);worst=max(worst,q-j)
            if q>=j or (margin<=1 and len(tight)<200):
                rec={'rank':j,'k':k,'mu':math.sqrt(k*k-4*j),'r':math.sqrt(1-4*j/(k*k)),'common_phase_bound':q,'disk_difference':D,'threshold':a}
                (failures if q>=j else tight).append(rec)
        print(j,'worst count-rank',worst,'failures',len(failures),'elapsed',round(time.time()-tic,2),flush=True)
        if failures: break
    out={'status':'ordinary floating point diagnostic only, no continuum or tail certificate','cap':cap,'samples':samples,'tests':tests,'elapsed_seconds':time.time()-tic,'minimum_margin':minimum,'failures':failures,'first_tight_cases':tight}
    (HERE/'search_criterion.json').write_text(json.dumps(out,indent=2)+'\n')
    return out
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--cap',type=int,default=128);p.add_argument('--samples',type=int,default=501);a=p.parse_args();run(a.cap,a.samples)
