#!/usr/bin/env python3
"""Finite-degree phase-density tests; floating point diagnostics, not certificates."""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[name] = '1'
import argparse, json, math, time
from pathlib import Path
import numpy as np
from scipy.special import jv, yv
from scipy.linalg import toeplitz, eigvalsh

HERE = Path(__file__).resolve().parent

def phase_b(t, M):
    m=np.arange(M+1); J=jv(m,t); Y=yv(m,t)
    theta=np.unwrap(np.arctan2(Y,J)[::-1])[::-1]
    assert J[-1]>=0 and Y[-1]<0
    assert abs(theta[-1]+np.pi/2)<.001
    assert np.max(np.abs(np.diff(theta)))<.6*np.pi
    return theta/np.pi+.5

def exact_sample(k, delta, degrees=(3,4,8,16,32)):
    j=round((2*k*delta-delta*delta)/4)
    k=2*j/delta+delta/2; mu=k-delta
    assert j>=4 and mu>0
    M=math.ceil(k+20*k**(1/3)+50)
    bo=phase_b(k,M); bi=phase_b(mu,M)
    weights=np.r_[1,np.full(M,2)]
    h=np.empty(max(degrees)+1,dtype=complex)
    h[0]=np.dot(weights,bo-bi)-j
    zo=np.exp(2j*np.pi*bo); zi=np.exp(2j*np.pi*bi)
    for n in range(1,len(h)):
        h[n]=np.dot(weights,zo**n-zi**n)/(2j*np.pi*n)
    eig={str(N):float(eigvalsh(toeplitz(h[:N+1]),subset_by_index=[0,0])[0]) for N in degrees}
    D=int(np.dot(weights,np.floor(bo)-np.floor(bi)))
    vals=np.r_[1-(bo-np.floor(bo)),1-(bi-np.floor(bi))]
    changes=np.r_[weights,-weights]
    idx=np.argsort(vals,kind='stable'); vals=vals[idx];changes=changes[idx]
    starts=np.r_[True, vals[1:]!=vals[:-1]]
    counts=D+np.cumsum(np.add.reduceat(changes,np.flatnonzero(starts)))
    vv=vals[starts]; eligible=(vv>1e-10)&(vv<1-1e-10)
    minimum=min(D,int(counts[eligible].min()))
    return dict(j=j,k=k,mu=mu,delta=delta,s=delta/math.sqrt(k),M=M,
                toeplitz_excess=eig, scalar_slack=j-minimum,
                coefficients=[[float(x.real),float(x.imag)] for x in h])

def main(samples):
    rng=np.random.default_rng(151020261); tic=time.time(); rows=[]
    worst={str(n):None for n in (3,4,8,16,32)}
    for q in range(samples):
        k=10**rng.uniform(2.8,4.2); delta=math.sqrt(k)*10**rng.uniform(-1.3,.6)
        row=exact_sample(k,delta); rows.append(row)
        for n,val in row['toeplitz_excess'].items():
            if worst[n] is None or val/math.sqrt(row['k'])>worst[n]['toeplitz_excess'][n]/math.sqrt(worst[n]['k']):
                worst[n]=row
        if q%50==0:
            print(q,{n:round(x['toeplitz_excess'][n]/math.sqrt(x['k']),5) for n,x in worst.items()},flush=True)
    out=dict(status='floating-point diagnostic, not a certified phase branch, tail, or eigenvalue calculation',
             seed=151020261, samples=samples, elapsed_seconds=time.time()-tic,
             failures={n:sum(x['toeplitz_excess'][n]>=0 for x in rows) for n in worst},
             worst=worst,rows=rows)
    (HERE/'toeplitz_diagnostic.json').write_text(json.dumps(out,indent=2)+'\n')
    print('failures',out['failures'],'seconds',out['elapsed_seconds'],flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--samples',type=int,default=400)
    main(parser.parse_args().samples)
