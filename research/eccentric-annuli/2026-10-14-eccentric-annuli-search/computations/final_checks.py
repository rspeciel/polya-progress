#!/usr/bin/env python3
"""Check retained spectra, normalization, refinement comparisons and provenance."""
from pathlib import Path
import hashlib,json
import numpy as np
HERE=Path(__file__).resolve().parent
def read(name):return json.loads((HERE/name).read_text())
def check(rec):
    assert 0<rec['r']<1 and 0<=rec['eta']<1
    assert abs(rec['d']-rec['eta']*(1-rec['r']))<1e-15
    x=np.asarray(rec['eigenvalues']);assert np.isfinite(x).all() and min(x)>0
    assert np.all(np.diff(x)>=-1e-10)
    ratio=(1-rec['r']**2)*x/(4*np.arange(1,len(x)+1))
    assert abs(min(ratio)-rec['best_ratio'])<1e-12
    assert int(np.argmin(ratio))+1==rec['best_rank']
    assert min(ratio)>1
    return float(min(ratio))
checked=0
for name in ['core_sweep.jsonl','optimization.jsonl','thin_checks.jsonl']:
    for line in (HERE/name).read_text().splitlines():
        check(json.loads(line));checked+=1
comparisons=[]
for first,second,cap in [
    ('near_concentric_r0175_eta005.json','near_concentric_r0175_eta005_refined.json',256),
    ('highrank_r0175_eta005.json','highrank_r0175_eta005_refined.json',1024)]:
    a,b=read(first),read(second);check(a);check(b)
    x=np.array(a['eigenvalues'][:cap]);y=np.array(b['eigenvalues'][:cap])
    comparisons.append({'first':first,'second':second,'cap':cap,
                        'max_relative_difference':float(max(abs(x/y-1))),
                        'largest_upward_change_on_enlargement':float(max(y/x-1)),
                        'first_best_ratio':a['best_ratio'],'second_best_ratio':b['best_ratio']})
opt=[json.loads(x) for x in (HERE/'optimization.jsonl').read_text().splitlines()]
best=min(opt,key=lambda x:x['best_ratio']);fine=read('optimized_best_refined.json');check(fine)
assert best['r']==fine['r'] and best['eta']==fine['eta']
comparisons.append({'first':'best optimization record','second':'optimized_best_refined.json','cap':256,
                    'max_relative_difference':float(max(abs(np.array(best['eigenvalues'])/fine['eigenvalues']-1))),
                    'first_best_ratio':best['best_ratio'],'second_best_ratio':fine['best_ratio']})
thin=[]
records=[json.loads(x) for x in (HERE/'thin_checks.jsonl').read_text().splitlines()]
for a,b in zip(records[::2],records[1::2]):
    assert (a['r'],a['eta'])==(b['r'],b['eta'])
    thin.append({'r':a['r'],'eta':a['eta'],
                 'max_relative_prefix_change':float(max(abs(np.array(a['eigenvalues'])/b['eigenvalues']-1))),
                 'coarse_minimum':a['best_ratio'],'fine_minimum':b['best_ratio'],
                 'status':'not treated as converged or as an exclusion'})
hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(HERE.iterdir()) if p.is_file() and p.suffix in ('.py','.json','.jsonl') and p.name!='final_checks.json'}
out={'checked_sweep_spectra':checked,'convergence_comparisons':comparisons,
     'thin_truncation_checks':thin,'file_sha256':hashes,
     'scope':'floating spectrum and normalization checks; certificate checks have separate receipts'}
(HERE/'final_checks.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({k:v for k,v in out.items() if k!='file_sha256'},indent=2))
