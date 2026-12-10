#!/usr/bin/env python3
"""Reproduce the same-mesh cluster completeness diagnostic.

By default inspect saved runs.  --rerun recomputes 320/480-mode spectra on the
exact same saved polygon meshes.  Agreement is a numerical stability check,
not a certified enumeration of every low finite-element eigenvalue.
"""
import os
for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ[name] = '1'
import argparse
import hashlib
import json
import numpy as np
from audit import HERE, SEARCH, fem


def main(rerun=False):
    coarse_rows = [json.loads(s) for s in (SEARCH/'data'/'perimeter_results.jsonl').read_text().splitlines()]
    fine_rows = [json.loads(s) for s in (SEARCH/'data'/'highrank_results.jsonl').read_text().splitlines()]
    output = {
        'status':'same-mesh numerical cluster diagnostic; no completeness certificate',
        'finding':'The original 160-mode hex19 ARPACK solve omitted members of a nearly degenerate cluster.',
        'cases':[],
    }
    for label, name, counts in [
        ('hex19','hex_l2_p0.98_a0.00',[320,480]),
        ('hex37','hex_l3_p0.98_a0.00',[480]),
    ]:
        coarse = next(r for r in coarse_rows if r['id']==name)
        fine = next(r for r in fine_rows if r['id']==name)
        original_mesh = np.load(coarse['artifact'])
        runs = {}
        for count in counts:
            tag = f'{label}_same_mesh_count{count}'
            receipt = HERE/f'{tag}.json'
            if rerun:
                result = fem.solve(coarse['geometry'],HERE/'data',tag,count=count,
                    max_area=coarse['max_area'],level=coarse['boundary_level'],
                    mesh_path=coarse['artifact'],save_vectors=(count==320))
                receipt.write_text(json.dumps(result,indent=2,default=lambda x:x.item())+'\n')
            result = json.loads(receipt.read_text())
            saved = np.load(result['artifact'])
            assert np.array_equal(saved['p'],original_mesh['p'])
            assert np.array_equal(saved['t'],original_mesh['t'])
            assert np.array_equal(saved['interior'],original_mesh['interior'])
            assert result['geometry']==coarse['geometry']
            assert len(result['eigenvalues'])==count
            runs[count]=result
        guard = runs[480]
        old = np.asarray(coarse['eigenvalues'])
        new = np.asarray(guard['eigenvalues'])
        ratios = np.asarray(guard['ratios'])
        selected_rank = int(np.argmin(ratios[:160]))+1
        case = {
            'id':name, 'original_artifact':coarse['artifact'],
            'original_artifact_sha256':hashlib.sha256(open(coarse['artifact'],'rb').read()).hexdigest(),
            'same_mesh_and_dofs_verified':True,
            'original_best_rank':coarse['best_rank'],
            'original_best_ratio':coarse['best_ratio'],
            'guarded_first160_best_rank':selected_rank,
            'guarded_first160_best_ratio':float(ratios[selected_rank-1]),
            'max_relative_original_vs_guard_first160':float(np.max(abs(new[:160]/old-1))),
            'fine512_ratio_at_guarded_best_rank':fine['ratios'][selected_rank-1],
            'fixed_rank_comparisons':{
                str(k):{'original160':coarse['ratios'][k-1],
                        'guard480':guard['ratios'][k-1],
                        'fine512':fine['ratios'][k-1]}
                for k in [126,138,139,140,145,150,155,160]
            },
            'guard_receipts':[str(HERE/f'{label}_same_mesh_count{k}.json') for k in counts],
        }
        if 320 in runs:
            medium = np.asarray(runs[320]['eigenvalues'])
            case['max_relative_count320_vs_count480_first320']=float(np.max(abs(new[:320]/medium-1)))
        output['cases'].append(case)
    (HERE/'cluster_audit_results.json').write_text(json.dumps(output,indent=2)+'\n')
    print(json.dumps(output),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--rerun',action='store_true')
    main(parser.parse_args().rerun)
