#!/usr/bin/env python3
"""Independent reference controls and degree/quadrature refinement receipts."""
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import jn_zeros, jv, yv

from polynomial_ritz import spectrum, assemble

HERE=Path(__file__).resolve().parent


def disk_reference(count=200):
    values=[]
    for m in range(65):
        for x in jn_zeros(m,45):
            values.extend([float(x*x)]*(1 if m==0 else 2))
    return np.array(sorted(values)[:count])


def annulus_reference(radius, count=160):
    values=[]
    xs=np.arange(.05,65.001,.05)
    for m in range(65):
        def f(x):
            return jv(m,x)*yv(m,radius*x)-yv(m,x)*jv(m,radius*x)
        fs=f(xs)
        for i in range(len(xs)-1):
            if np.isfinite(fs[i]) and np.isfinite(fs[i+1]) and fs[i]*fs[i+1]<0:
                z=brentq(f,xs[i],xs[i+1],xtol=1e-12)
                values.extend([float(z*z)]*(1 if m==0 else 2))
    return np.array(sorted(values)[:count])


def main():
    p28=json.loads((HERE/'search_degree28.json').read_text())['results']
    own={r['name']:r for r in p28}
    cands=json.loads((HERE.parent.parent/'2026-10-14-circular-search-screen/computations/candidate_configurations.json').read_text())['configurations']
    other={c['id']:c for c in cands}
    own_names=['disk','ecc_r0.5_e0','ecc_r0.5_e0.94','pair_0.44_0.44_0.005_0',
               'random_6','ring_6_0.98']
    other_names=['ring3_f0.98_o0.65_a0.12','ring4_f0.98_o0.65_a0.12',
                 'core_ring5_s0.95_c0.95_a0.00','irregular6_t01']
    cases=[(n,own[n]['holes']) for n in own_names]
    for n in other_names:
        c=other[n]
        cases.append((n,[list(x)+[r] for x,r in zip(c['centers'],c['radii'])]))
    output=dict(status='floating diagnostic',refinements=[],controls={})
    reference_disk=disk_reference()
    reference_annulus=annulus_reference(.5)
    output['controls']['disk_reference']=reference_disk.tolist()
    output['controls']['annulus_radius_half_reference']=reference_annulus.tolist()
    for name,holes in cases:
        rows=[]
        for degree in [20,28,36]:
            row=spectrum(holes,degree,max_rank=160)
            row['name']=name
            if name=='disk':
                row['reference_relative_errors']=(np.array(row['eigenvalues'])/reference_disk[:len(row['eigenvalues'])]-1).tolist()
            elif name=='ecc_r0.5_e0':
                row['reference_relative_errors']=(np.array(row['eigenvalues'])/reference_annulus[:len(row['eigenvalues'])]-1).tolist()
            rows.append(row)
            print(name,degree,row['best_rank'],row['best_ratio'],flush=True)
        # Higher-order quadrature should reproduce the same polynomial matrices.
        check=spectrum(holes,28,extra=4,max_rank=160)
        check['name']=name
        denom=np.array(rows[1]['eigenvalues'])
        check['relative_change_from_exact_degree_rule']=(np.array(check['eigenvalues'])/denom-1).tolist()
        output['refinements'].append(dict(name=name,levels=rows,quadrature_check=check))
        (HERE/'refinement_checks.json').write_text(json.dumps(output,indent=2)+'\n')
    m,k=assemble([],0)
    output['controls']['degree_zero_disk_rayleigh_expected_6']=float(k[0,0]/m[0,0])
    (HERE/'refinement_checks.json').write_text(json.dumps(output,indent=2)+'\n')


if __name__=='__main__':
    main()
