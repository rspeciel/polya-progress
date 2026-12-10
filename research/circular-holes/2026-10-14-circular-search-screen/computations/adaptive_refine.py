#!/usr/bin/env python3
"""Refine the adaptive hexagonal winner and compare a matching baseline run."""
import json
from pathlib import Path
from adaptive_search import HERE, SOLVERDIR, solve


def main():
    resultpath=HERE/'adaptive_refinement.json'
    if resultpath.exists():raise RuntimeError('Refusing to overwrite prior refinement')
    summary=json.loads((HERE/'adaptive_summary.json').read_text())
    item=next(x for x in summary if x['family']=='hex19')
    c=item['best_geometry'];a=1-sum(r*r for r in c['radii'])
    result=solve(c,HERE/'adaptive_data',c['id']+'_refined',count=512,max_area=.00035*a,level=1)
    resultpath.write_text(json.dumps(result,indent=2,default=lambda x:x.item())+'\n')
    baselinepath=SOLVERDIR/'data/highrank_results.jsonl'
    allbaseline=[json.loads(l)for l in baselinepath.read_text().splitlines()]
    baseline=next(x for x in allbaseline if x['id']==item['seed_id'])
    assert baseline['requested_count']==512 and baseline['boundary_level']==1
    assert abs(baseline['max_area']-.00035*baseline['area_fraction'])<1e-15
    comparison={'coarse_winner_id':c['id'],'baseline_id':baseline['id'],
                'baseline_receipt':str(baselinepath),'refinement_receipt':str(resultpath),
                'baseline_full_minimum':{k:baseline[k]for k in ['best_ratio','best_rank','perimeter_ratio']},
                'adaptive_full_minimum':{k:result[k]for k in ['best_ratio','best_rank','perimeter_ratio']},
                'fixed_ranks':[{'rank':k,'baseline_ratio':baseline['ratios'][k-1],
                               'adaptive_ratio':result['ratios'][k-1],
                               'difference':result['ratios'][k-1]-baseline['ratios'][k-1]}
                               for k in [126,139,150,160]],
                'baseline_polygon_area_loss':baseline['area_loss_fraction'],
                'adaptive_polygon_area_loss':result['area_loss_fraction'],
                'status':'floating conforming Ritz diagnostics, no interval certificate'}
    (HERE/'adaptive_refinement_comparison.json').write_text(json.dumps(comparison,indent=2)+'\n')
    print(json.dumps(comparison,indent=2))


if __name__=='__main__':main()
