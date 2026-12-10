#!/usr/bin/env python3
"""Bounded high-perimeter search with all low Ritz modes in each objective.

No geometry is excluded by an unfavorable computed upper bound.
"""
import json
from pathlib import Path

import numpy as np
from scipy.optimize import differential_evolution

from polynomial_ritz import spectrum, valid

HERE=Path(__file__).resolve().parent


def geometry(parameters,m):
    radii=np.asarray(parameters[:m])
    radial_fraction=np.asarray(parameters[m:2*m])
    angles=np.concatenate(([0.0],parameters[2*m:]))
    distances=(1-radii)*radial_fraction
    return [(float(d*np.cos(t)),float(d*np.sin(t)),float(r))
            for d,t,r in zip(distances,angles,radii)]


def main():
    records=[]
    outcomes=[]
    for m,perimeter_floor,seed in [(3,1.05,3141026),(4,1.30,4141026)]:
        calls=0
        best=10.0
        def objective(x):
            nonlocal calls,best
            calls+=1
            holes=geometry(x,m)
            deficit=max(0.0,perimeter_floor-sum(h[2] for h in holes))
            overlaps=0.0
            for i,(a,b,r) in enumerate(holes):
                for c,d,s in holes[:i]:
                    overlaps+=max(0.0,r+s+.001-np.hypot(a-c,b-d))
            if deficit or overlaps or not valid(holes):
                return 5+deficit+overlaps
            row=spectrum(holes,18,max_rank=65)
            row['iteration_call']=calls
            row['family_holes']=m
            records.append(row)
            score=row['best_ratio']
            if score<best:
                best=score
                print(m,calls,'feasible',len(records),'best',score,'rank',row['best_rank'],flush=True)
            return score
        bounds=[(.22,.47) if m==3 else (.18,.41)]*m+[(.70,.997)]*m
        bounds += [(2*np.pi*j/m-.45,2*np.pi*j/m+.45) for j in range(1,m)]
        optimum=differential_evolution(objective,bounds,seed=seed,popsize=7,maxiter=35,
                                     tol=1e-5,atol=0,polish=False,workers=1,updating='immediate')
        best_row=min((r for r in records if r['family_holes']==m),key=lambda r:r['best_ratio'])
        refined=[]
        for degree in [26,34]:
            refined.append(spectrum(best_row['holes'],degree,max_rank=160))
        outcomes.append(dict(m=m,sum_r_floor=perimeter_floor,seed=seed,total_calls=calls,
                             optimizer_message=str(optimum.message),best_parameters=optimum.x.tolist(),
                             best_degree18=best_row,refinements=refined))
        (HERE/'high_perimeter_optimization.json').write_text(json.dumps(dict(
            status='floating conforming-Ritz discovery; no counterexample certificate',
            optimizer=dict(method='scipy differential_evolution',popsize=7,maxiter=35,degree=18,
                           objective='min over ranks 1..65 of A lambda_Ritz/(4 pi k)'),
            outcomes=outcomes,evaluations=records),indent=2)+'\n')


if __name__=='__main__':
    main()
