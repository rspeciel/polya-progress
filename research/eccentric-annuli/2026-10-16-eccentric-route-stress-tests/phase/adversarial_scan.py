#!/usr/bin/env python3
"""Dense, floating-point search for failure of the worst-shift bound.

Every row is on an integer-area shell. All sampled shifts of the finite
angular vectors are checked by exact discrete convolution (evaluated in
floating point), including the disjoint-support value. No interval claim.
"""
import json, math, time
from pathlib import Path
import numpy as np
from scipy.optimize import differential_evolution
from phase_stress import phase_data, shift_distances, weighted_H
HERE=Path(__file__).resolve().parent

def evaluate(j,r):
    k=2*math.sqrt(j/(1-r*r)); mu=r*k
    a,b=phase_data(k),phase_data(mu)
    shifts,D=shift_distances(a,b)
    idx=int(np.argmin(D))
    required=a['F']-b['F']-j
    return dict(j=int(j),r=float(r),k=k,mu=mu,delta=k-mu,
                required=required,H=float(D[idx]),shift=int(shifts[idx]),
                excess=float(required-D[idx]/(3*np.pi)),
                Fcorrection=float(required-(k-mu)/2),
                four_k_loss=float(4*k-D[idx]))

def main():
    started=time.time();rows=[]; best=None
    for r in [.20500001,.206,.21,.22,.25]:
        for j in range(2001,5001):
            row=evaluate(j,r); rows.append(row)
            if best is None or row['excess']>best['excess']:
                best=row
                if row['excess']>=0: print(json.dumps(row),flush=True)
    # The mathematical rank stays integral; optimizer explores its rounded
    # values and the continuous radius. Independent seed is fixed.
    boxes=[(2001,20000,.20500001,.35),(513,4000,.80000001,.85),
           (65,2000,.85000001,.9999)]
    optimizations=[]
    for jlo,jhi,rlo,rhi in boxes:
        def objective(z):
            return -evaluate(int(round(z[0])),float(z[1]))['excess']
        opt=differential_evolution(objective,[(jlo,jhi),(rlo,rhi)],
                                   seed=1967,popsize=20,maxiter=80,tol=1e-8,
                                   polish=False,updating='immediate')
        row=evaluate(int(round(opt.x[0])),float(opt.x[1]));rows.append(row)
        optimizations.append(dict(box=[jlo,jhi,rlo,rhi],evaluations=opt.nfev,
                                  success=bool(opt.success),best=row))
    rows.sort(key=lambda q:q['excess'],reverse=True)
    result=dict(status='Floating-point adversarial search only.',
                dense_shells=15000,dense_failures=sum(q['excess']>=0 for q in rows),
                optimizations=optimizations,best_100=rows[:100],
                runtime_seconds=time.time()-started)
    (HERE/'adversarial.json').write_text(json.dumps(result,indent=2))
    # All dense values kept, not just selected extrema.
    (HERE/'adversarial_all.json').write_text(json.dumps(rows,separators=(',',':')))
    print(json.dumps(dict(dense_shells=result['dense_shells'],
                         failures=result['dense_failures'],best=rows[0],
                         optimizations=optimizations,
                         runtime_seconds=result['runtime_seconds']),indent=2))

if __name__=='__main__':main()
