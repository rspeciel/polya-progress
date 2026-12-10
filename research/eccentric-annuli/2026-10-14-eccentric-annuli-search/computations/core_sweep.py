#!/usr/bin/env python3
"""Independent dense, exact-boundary spectral discovery scan.

Finite truncations give upper comparisons only. Full selected eigenvalue
lists and truncation parameters are retained; no uncomputed tail is excluded.
"""
from conformal_spectrum import solve, parameters
from pathlib import Path
import numpy as np
import json,time

HERE=Path(__file__).resolve().parent
out=HERE/'core_sweep.jsonl'
points=[(float(round(r,4)),float(eta)) for r in np.arange(.4,.951,.05)
        for eta in [.1,.2,.3,.4,.5,.6]]
rng=np.random.default_rng(20261014)
points += [(float(r),float(e)) for r,e in zip(rng.uniform(.41,.96,48),rng.uniform(.05,.7,48))]
(HERE/'core_parameters.json').write_text(json.dumps(points,indent=2)+'\n')
completed=set()
if out.exists():
    completed={(rec['r'],rec['eta']) for rec in map(json.loads,out.read_text().splitlines())}
for r,eta in points:
    if (r,eta) in completed: continue
    d,q,a,ell=parameters(r,eta)
    count=128
    frequency=np.sqrt(4*count/(1-r*r))
    nr=int(np.ceil(2.2*frequency*(1-r)*(1+eta)/np.pi))+12
    ma=int(np.ceil(frequency*(1+q)/(1-q)))+12
    rec=solve(r,eta,nr,ma,count,family='legendre')
    rec['purpose']='128-rank independent discovery; truncation not certified'
    with out.open('a') as f:f.write(json.dumps(rec)+'\n')
    print(json.dumps({k:rec[k] for k in ['r','eta','nr','ma','best_rank','best_ratio','elapsed_seconds']}),flush=True)
