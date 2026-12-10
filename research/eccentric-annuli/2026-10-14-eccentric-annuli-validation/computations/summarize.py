#!/usr/bin/env python3
"""Summarize retained audit spectra; does not run eigensolvers."""
import hashlib
import json
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
data=HERE/'data'
rows=[]
for receipt in sorted(data.glob('*_results.jsonl')):
    for line in receipt.read_text().splitlines():
        if not line.strip():
            continue
        record=json.loads(line)
        values=np.array(record['eigenvalues'])
        arrays=np.load(record['artifact'])
        assert np.array_equal(values,arrays['eigenvalues'])
        assert np.all(np.diff(values)>=0) and np.all(values>0)
        ratios=(1-record['r']**2)*values/(4*np.arange(1,len(values)+1))
        assert np.max(abs(ratios-np.array(record['ratios'])))<1e-13
        row={k:record[k] for k in ['id','tag','r','eta','d','requested_count',
            'reported_count','free_dofs','triangles','elapsed_seconds',
            'max_relative_residual','mass_gram_error','containment_check']}
        row['minima']={}
        for cutoff in [32,64,128,256,512,1024]:
            if cutoff<=record['reported_count']:
                rank=int(np.argmin(ratios[:cutoff]))+1
                row['minima'][str(cutoff)]={'rank':rank,'ratio':float(ratios[rank-1]),
                    'eigenvalue':float(values[rank-1]),'count_deficit':float(rank*(ratios[rank-1]-1))}
        rows.append(row)

comparisons=[]
root=HERE.parents[1]/'2026-10-14-eccentric-annuli-search/computations'
femfile=data/'fine_r0.20_eta0.50.npz'
if femfile.exists():
    fem=np.load(femfile)['eigenvalues']
    for path in sorted(root.glob('*r02_eta05.json')):
        record=json.loads(path.read_text())
        if 'eigenvalues' not in record:
            continue
        vals=np.asarray(record['eigenvalues'])
        comp={'root_artifact':str(path),'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
              'fem_artifact':str(femfile),'r':.2,'eta':.5,'cutoff_comparisons':{}}
        for cutoff in [16,32,64,128,256,384]:
            if cutoff<=min(len(vals),len(fem)):
                discrepancy=vals[:cutoff]/fem[:cutoff]-1
                comp['cutoff_comparisons'][str(cutoff)]={
                    'min_relative_root_minus_fem':float(discrepancy.min()),
                    'max_relative_root_minus_fem':float(discrepancy.max())}
        comparisons.append(comp)

result={'fem_records':rows,'root_fem_comparisons':comparisons}
(HERE/'summary.json').write_text(json.dumps(result,indent=2)+'\n')
for row in rows:
    print(row['tag'],row['minima'].get(str(row['reported_count'])),
          'elapsed',round(row['elapsed_seconds'],1),'dofs',row['free_dofs'])
