#!/usr/bin/env python3
"""Oversample the three winners and two unaudited baselines on identical meshes."""
import json
import numpy as np
from adaptive_search import HERE, PROJECT, solve


def first160(row):
    r=np.asarray(row['ratios'])[:160]
    k=int(np.argmin(r[2:]))+3
    return {'ratio':float(r[k-1]),'rank':k}


def main():
    receipt=HERE/'adaptive_guard_results.jsonl'
    if receipt.exists():raise RuntimeError('Refusing to overwrite guard receipt')
    oldrows=[json.loads(l)for l in (HERE/'adaptive_results.jsonl').read_text().splitlines()]
    summary=json.loads((HERE/'adaptive_summary.json').read_text())
    targets=[]
    for item in summary:
        if item['family']!='hex19':
            targets.append(next(r for r in oldrows if r['id']==f'adaptive_{item["family"]}_000'))
        targets.append(next(r for r in oldrows if r['id']==item['best_id']))
    guarded={}
    for old in targets:
        c=old['geometry']
        row=solve(c,HERE/'adaptive_data',c['id']+'_guard480',count=480,
                  max_area=old['max_area'],level=old['boundary_level'],mesh_path=old['artifact'])
        olddata=np.load(old['artifact']);newdata=np.load(row['artifact'])
        assert np.array_equal(olddata['p'],newdata['p']) and np.array_equal(olddata['t'],newdata['t'])
        row['first160_minimum']=first160(row)
        row['old_first160_minimum']=first160(old)
        row['old_receipt_id']=old['id']
        row['old_max_relative_first160_excess']=float(np.max(np.asarray(old['eigenvalues'])/np.asarray(row['eigenvalues'])[:160]-1))
        with receipt.open('a')as f:f.write(json.dumps(row,default=lambda x:x.item())+'\n')
        guarded[old['id']]=row
        print(json.dumps({k:row[k]for k in ['id','first160_minimum','old_first160_minimum','old_max_relative_first160_excess']}),flush=True)
        if row['first160_minimum']['ratio']<1:
            print('POSSIBLE VIOLATION: notify root',flush=True)
    auditpath=PROJECT/'research/circular-holes/2026-10-14-circular-search-audit/hex19_same_mesh_count480.json'
    hexbase=json.loads(auditpath.read_text())
    guarded['adaptive_hex19_000']=hexbase
    comparisons=[]
    for item in summary:
        base=guarded[f'adaptive_{item["family"]}_000'];winner=guarded[item['best_id']]
        comparisons.append({'family':item['family'],'original_id':item['seed_id'],
             'winner_id':item['best_id'],'original_first160':first160(base),
             'winner_first160':first160(winner),
             'original_full480':{'ratio':base['best_ratio'],'rank':base['best_rank']},
             'winner_full480':{'ratio':winner['best_ratio'],'rank':winner['best_rank']},
             'fixed_ranks':[{'rank':k,'original_ratio':base['ratios'][k-1],
                 'winner_ratio':winner['ratios'][k-1]}for k in [126,133,139,150,160]]})
    output={'comparison':'same original meshes, 480 requested eigenpairs, compare ranks at most160',
            'hex19_original_owner':str(auditpath),'families':comparisons,
            'spectral_evaluations_this_script':len(targets),
            'status':'floating diagnostics; oversampling is a stability check, not a completeness certificate'}
    (HERE/'adaptive_guard_comparison.json').write_text(json.dumps(output,indent=2)+'\n')
    print(json.dumps(output,indent=2),flush=True)


if __name__=='__main__':main()
