#!/usr/bin/env python3
"""Dense diagnostic radius search for the rank-256 concentric comparator."""
import json
import time
import numpy as np
from scipy.optimize import minimize_scalar
from annulus_baseline import HERE,spectrum,summaries

def main():
    start=time.time();cap=256
    radii=np.unique(np.r_[0.,.0001,.0005,np.arange(.001,.801,.001),
                         np.arange(.8025,.991,.0025),.995,.999])
    rows=[];all_modes=[]
    for i,r in enumerate(radii):
        modes=spectrum(float(r),cap);all_modes.append(modes)
        rows.append(summaries(r,modes)[-1])
        if i%25==0:print(json.dumps({'i':i,'r':r,'elapsed':time.time()-start}),flush=True)
    np.savez_compressed(HERE/'dense_cap256_spectra.npz',radii=radii,modes=np.asarray(all_modes))
    seeds=[]
    for row in sorted([x for x in rows if x['r']>=.145],key=lambda x:x['ratio']):
        if all(abs(row['r']-s)>.004 for s in seeds):seeds.append(row['r'])
        if len(seeds)>=18:break
    refinements=[]
    for seed in seeds:
        def objective(r):return summaries(r,spectrum(r,cap))[-1]['ratio']
        fit=minimize_scalar(objective,bounds=(max(.145,seed-.0015),min(.999,seed+.0015)),
                            method='bounded',options={'xatol':2e-10,'maxiter':60})
        row=summaries(fit.x,spectrum(fit.x,cap))[-1];row['seed']=seed
        refinements.append(row);print(json.dumps(row),flush=True)
    combined=rows+refinements
    result={'scope':'dense sampled radii plus local minimization; not a global optimization certificate',
            'cap':cap,'grid_count':len(radii),'rows':rows,'refinements':refinements,
            'best_unrestricted':min(combined,key=lambda s:s['ratio']),
            'best_r_ge_0145':min([s for s in combined if s['r']>=.145],key=lambda s:s['ratio']),
            'elapsed_seconds':time.time()-start}
    (HERE/'dense_cap256_summary.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:result[k] for k in ('best_unrestricted','best_r_ge_0145','elapsed_seconds')}),flush=True)

if __name__=='__main__':main()
