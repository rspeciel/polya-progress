#!/usr/bin/env python3
"""Local numerical search for small rank-capped gaps, not a global optimizer."""
from conformal_spectrum import solve
from scipy.optimize import minimize
import numpy as np
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent
receipt=HERE/'optimization.jsonl'
cache={}
def objective(x):
    r,eta=map(float,x)
    if not (.145<=r<=.4 and 0<=eta<=.22):
        return 10+np.linalg.norm(x)
    key=(r,eta)
    if key not in cache:
        rec=solve(r,eta,nr=30,ma=48,count=256,family='legendre')
        cache[key]=rec['best_ratio']
        with receipt.open('a') as f:f.write(json.dumps(rec)+'\n')
        print(json.dumps({k:rec[k] for k in ['r','eta','best_rank','best_ratio','elapsed_seconds']}),flush=True)
    return cache[key]

results=[]
for seed in [[.175,.05],[.25,.06],[.145,.1]]:
    result=minimize(objective,seed,method='Nelder-Mead',
                    options={'maxfev':110,'xatol':2e-5,'fatol':1e-7})
    results.append({'seed':seed,'x':result.x.tolist(),'value':float(result.fun),
                    'success':bool(result.success),'message':str(result.message),'evaluations':result.nfev})
    (HERE/'optimization_summary.json').write_text(json.dumps(results,indent=2)+'\n')
