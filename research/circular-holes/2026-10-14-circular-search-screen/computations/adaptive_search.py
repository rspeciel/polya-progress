#!/usr/bin/env python3
"""Bounded adaptive FEM perturbations preserving large hole perimeter.

Imports the main branch's conforming P2 solver without modifying it. Retains
every successful geometry, mesh, spectrum and residual in this branch.
"""
import hashlib
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE=Path(__file__).resolve().parent
PROJECT=HERE.parents[3]
SOLVERDIR=PROJECT/'research/circular-holes/2026-10-14-high-perimeter-circular-search/computations'
sys.path.insert(0,str(SOLVERDIR))
from circular_fem import geometry, solve


def feasible(c, floor):
    try:
        cc,rr,info=geometry(c)
        return (info['perimeter_ratio']>=floor and min(rr)>.005
                and info['area_fraction']>.05 and info['outer_gap']>=.001
                and info['pair_gap']>=.001)
    except (AssertionError,ValueError): return False


def proposal(parent,rng,floor,serial):
    centers=np.array(parent['centers']);radii=np.array(parent['radii'])
    cc,rr,info=geometry(parent)
    n=len(rr); i=int(rng.integers(n));kind=serial%7
    gap=max(.001,min(info['outer_gap'],info['pair_gap']))
    if kind==0:
        # Simultaneous radius perturbations; negative mean allows small moves
        # away from a near-contact starting configuration.
        radii*=np.exp(rng.normal(-.002,.013,n))
    elif kind==1:
        centers+=rng.normal(0,min(.008,.7*gap),centers.shape)
    elif kind==2:
        radii[i]*=math.exp(rng.normal(0,.04))
    elif kind==3:
        centers[i]+=rng.normal(0,min(.018,2*gap),2)
    elif kind==4:
        j=int(rng.integers(n-1));j+=j>=i
        transfer=rng.normal(0,.018)*min(radii[i],radii[j])
        radii[i]+=transfer;radii[j]-=transfer
    elif kind==5:
        # Coherent expansion or contraction, followed by nonsymmetric noise.
        centers*=math.exp(rng.normal(0,.004))
        radii*=math.exp(rng.normal(-.002,.004))
        centers+=rng.normal(0,min(.003,.2*gap),centers.shape)
    else:
        radii*=np.exp(rng.normal(-.001,.008,n))
        centers+=rng.normal(0,min(.005,.3*gap),centers.shape)
    c={'id':f'adaptive_candidate_{serial:05d}',
       'centers':centers.tolist(),'radii':radii.tolist()}
    return c if feasible(c,floor) else None


def exact_decimal_feasible(c):
    cc=[[Fraction(str(x)) for x in v]for v in c['centers']]
    rr=[Fraction(str(r)) for r in c['radii']]
    gap=Fraction(1,1000)
    for c,r in zip(cc,rr):
        assert sum(x*x for x in c)<=(1-r-gap)**2
    for i in range(len(rr)):
        for j in range(i):
            assert sum((x-y)**2 for x,y in zip(cc[i],cc[j]))>=(rr[i]+rr[j]+gap)**2


def main():
    out=HERE/'adaptive_data';out.mkdir(exist_ok=True)
    receipt=HERE/'adaptive_results.jsonl'
    if receipt.exists() and receipt.stat().st_size:
        raise RuntimeError('Refusing to overwrite prior adaptive receipt')
    broad=[json.loads(l) for l in (SOLVERDIR/'data/broad_results.jsonl').read_text().splitlines()]
    predicates=[('ring10',lambda x:x['holes']==10 and x['perimeter_ratio']>=2 and x['id'].startswith('ring10')),
                ('core_ring12',lambda x:x['holes']==13 and x['perimeter_ratio']>=2.7 and x['id'].startswith('core_ring12')),
                ('hex19',lambda x:x['holes']==19 and x['perimeter_ratio']>=3.5)]
    seeds=[(name,min([x for x in broad if 'best_ratio'in x and test(x)],key=lambda x:x['best_ratio']))
           for name,test in predicates]
    settings={'random_seed':2026101451,'successes_per_family':34,'ranks':160,
              'relative_max_area':.0012,'boundary_level':0,'minimum_gap':.001,
              'minimum_perimeter_fraction_of_seed':.95,
              'solver_source':str(SOLVERDIR/'circular_fem.py'),
              'solver_sha256':hashlib.sha256((SOLVERDIR/'circular_fem.py').read_bytes()).hexdigest(),
              'seeds':[{k:x[k] for k in ['id','geometry','best_ratio','perimeter_ratio']}for _,x in seeds]}
    (HERE/'adaptive_settings.json').write_text(json.dumps(settings,indent=2)+'\n')
    rng=np.random.default_rng(settings['random_seed']);allresults=[];summary=[]
    for label,seedrow in seeds:
        seed=seedrow['geometry']; floor=.95*seedrow['perimeter_ratio']
        incumbent=seed;best=float('inf');nsolve=0;serial=0;accepted=[];errors=[]
        while nsolve<settings['successes_per_family']:
            serial+=1
            if serial>25000: raise RuntimeError('Too many infeasible proposals')
            if nsolve==0:c={k:seed[k]for k in ['id','centers','radii']}; parent_id='seed'
            else:
                draw=rng.random()
                parent=incumbent if draw<.8 else (seed if draw<.9 else accepted[int(rng.integers(len(accepted)))]['geometry'])
                parent_id=parent['id'];c=proposal(parent,rng,floor,serial)
                if c is None:continue
            c['id']=f'adaptive_{label}_{nsolve:03d}'
            exact_decimal_feasible(c)
            a=1-sum(r*r for r in c['radii'])
            try:
                result=solve(c,out,c['id'],count=160,max_area=.0012*a,level=0)
            except Exception as e:
                failure={'family':label,'serial':serial,'geometry':c,'error':repr(e)}
                errors.append(failure)
                with (HERE/'adaptive_errors.jsonl').open('a')as f:f.write(json.dumps(failure)+'\n')
                if len(errors)>10:raise
                continue
            previous=best
            improved=result['best_ratio']<best
            if improved:incumbent=c;best=result['best_ratio']
            result.update(search_family=label,proposal_serial=serial,parent_id=parent_id,
                          perimeter_floor=floor,improved_incumbent=improved,
                          previous_best=None if not math.isfinite(previous)else previous)
            with receipt.open('a')as f:f.write(json.dumps(result,default=lambda x:x.item())+'\n')
            allresults.append(result);accepted.append(result);nsolve+=1
            print(json.dumps({k:result[k]for k in ['id','best_ratio','best_rank','perimeter_ratio','improved_incumbent','elapsed_seconds']}),flush=True)
            if result['best_ratio']<1:
                (HERE/'adaptive_possible_violation.json').write_text(json.dumps(result,indent=2,default=lambda x:x.item())+'\n')
                print('POSSIBLE VIOLATION: stop for independent refinement',flush=True)
                return
        winner=min(accepted,key=lambda x:x['best_ratio'])
        summary.append({'family':label,'seed_id':seedrow['id'],
            'same_resolution_seed_ratio':accepted[0]['best_ratio'],
            'best_id':winner['id'],'best_ratio':winner['best_ratio'],
            'best_rank':winner['best_rank'],'perimeter_ratio':winner['perimeter_ratio'],
            'perimeter_floor':floor,'successful_solves':nsolve,'proposal_attempts':serial,
            'solver_errors':len(errors),'best_geometry':winner['geometry'],
            'best_artifact':winner['artifact']})
        (HERE/'adaptive_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps({'complete':True,'solves':len(allresults),'summary':summary}),flush=True)


if __name__=='__main__':main()
