#!/usr/bin/env python3
"""Reproduce the coordinator-supplied finalist's concentric comparison."""
import json
import numpy as np
from annulus_baseline import HERE,spectrum,summaries

cases=[('eccentric_finalist',.17580432573879845,.04862980345175034,249,1.0566070106153638),
       ('eccentric_refined_finalist',.14674082964423674,.09921393181052812,252,1.0541275169446926)]
for name,r,eta,k,ecc in cases:
    m=spectrum(r,256)
    ratio=(1-r*r)*m[:,0]/(4*np.arange(1,257))
    best=summaries(r,m)[-1]
    np.savez_compressed(HERE/f'{name}_concentric.npz',r=r,modes=m)
    row={'r':r,'eta':eta,f'eccentric_ratio{k}':ecc,
         'eccentric_value_provenance':'supplied by coordinating eccentric-domain numerical investigation; not recomputed by this script',
         'concentric_best_cap256':best,f'concentric_ratio{k}':float(ratio[k-1]),
         f'concentric_lambda{k}':float(m[k-1,0]),
         'gap_reduction_same_rank':float((ratio[k-1]-ecc)/(ratio[k-1]-1)),
         'gap_reduction_same_radius_min':float((best['ratio']-ecc)/(best['ratio']-1)),
         'gap_reduction_restricted_optimum':float((1.0572924338809442-ecc)/.05729243388094418)}
    (HERE/f'{name}_matching.json').write_text(json.dumps(row,indent=2)+'\n')
    print(json.dumps(row,indent=2))
