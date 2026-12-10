#!/usr/bin/env python3
"""Read-only replay of search records and refined-mesh geometry.

The receipt records the current input snapshot; rerunning after an extended
search updates this auditor-owned receipt without rerunning the PDE solver.
"""
import os
for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ[name] = '1'
import hashlib
import json
from pathlib import Path
import numpy as np
from audit import geometry_audit

HERE = Path(__file__).resolve().parent
DATA = HERE.parent/'2026-10-14-high-perimeter-circular-search'/'computations'/'data'


def check_record(record):
    vals = np.asarray(record['eigenvalues'])
    ratios = np.asarray(record['ratios'])
    a = 1-sum(r*r for r in record['geometry']['radii'])
    assert len(vals) == len(ratios) == record['requested_count']
    assert np.all(np.diff(vals) >= 0) and np.all(vals > 0)
    expect = a*vals/(4*np.arange(1, len(vals)+1))
    assert np.max(abs(expect-ratios)) < 1e-12
    k = int(np.argmin(ratios[2:]))+3
    assert k == record['best_rank']
    assert abs(ratios[k-1]-record['best_ratio']) < 1e-13
    assert abs((ratios[k-1]-1)*k-record['best_count_defect']) < 1e-11
    saved = np.load(record['artifact'])
    assert np.array_equal(saved['eigenvalues'], vals)
    assert np.array_equal(saved['ratios'], ratios)
    residual = saved['relative_residuals']
    assert len(residual) == len(vals) and np.all(np.isfinite(residual))
    assert max(residual) < 1e-7
    assert abs(max(residual)-record['max_relative_residual']) < 1e-15
    assert record['mass_gram_error'] < 1e-6
    return {
        'id':record['id'], 'count':len(vals),
        'best_rank':k, 'best_ratio':float(ratios[k-1]),
        'best_count_defect':float((ratios[k-1]-1)*k),
        'saved_residual_max':float(max(residual)),
    }


def main():
    report = {'status':'floating stored-record and geometry audit, not interval certification',
              'spectral_completeness':'NOT verified; hex19 original160-mode solve is known to omit low cluster members. See cluster_audit_results.json.',
              'sources':{}, 'record_summaries':{}, 'refined_geometry_audits':[],
              'many_hole_geometry_audit':None,
              'final_selected_geometry_audits':[], 'many_hole_guard_checks':[],
              'fixed_rank_comparisons':[]}
    banks = {}
    for prefix in ['broad','perimeter','highrank','manyholes','refined']:
        path = DATA/f'{prefix}_results.jsonl'
        if not path.exists():
            continue
        raw = path.read_bytes()
        rows = [json.loads(s) for s in raw.splitlines()]
        valid = [r for r in rows if 'error' not in r]
        banks[prefix] = {r['id']:r for r in valid}
        checks = [check_record(r) for r in valid]
        report['sources'][prefix] = {
            'path':str(path), 'sha256':hashlib.sha256(raw).hexdigest(),
            'records':len(rows), 'successful':len(valid),
            'errors':[r for r in rows if 'error' in r],
        }
        report['record_summaries'][prefix] = checks
    for fine in banks['highrank'].values():
        report['refined_geometry_audits'].append(geometry_audit(fine))
        for prefix in ['broad','perimeter']:
            coarse = banks[prefix].get(fine['id'])
            if coarse is None:
                continue
            assert fine['geometry'] == coarse['geometry']
            k = coarse['best_rank']
            length = min(len(coarse['ratios']),len(fine['ratios']))
            delta = np.asarray(fine['ratios'][:length])-np.asarray(coarse['ratios'][:length])
            report['fixed_rank_comparisons'].append({
                'id':fine['id'], 'coarse_source':prefix,
                'coarse_max_area':coarse['max_area'],
                'fine_max_area':fine['max_area'],
                'coarse_boundary_level':coarse['boundary_level'],
                'fine_boundary_level':fine['boundary_level'],
                'rank':k, 'coarse_ratio':coarse['ratios'][k-1],
                'fine_ratio_at_same_rank':fine['ratios'][k-1],
                'ratio_change_at_same_rank':float(delta[k-1]),
                'first_comparison_ranks':length,
                'maximum_fine_minus_coarse':float(delta.max()),
                'minimum_fine_minus_coarse':float(delta.min()),
                'coarse_polygon_area_loss_fraction':coarse.get('area_loss_fraction'),
                'fine_polygon_area_loss_fraction':fine.get('area_loss_fraction'),
            })
    if banks.get('manyholes'):
        most_perimeter = max(banks['manyholes'].values(), key=lambda x:x['perimeter_ratio'])
        report['many_hole_geometry_audit'] = geometry_audit(most_perimeter)
    for record in banks.get('refined',{}).values():
        report['final_selected_geometry_audits'].append(geometry_audit(record))
        limit=record['reported_rank_limit']
        reported_rank=int(np.argmin(record['ratios'][2:limit]))+3
        assert reported_rank==record['reported_best_rank']
        assert record['reported_best_ratio']==record['ratios'][reported_rank-1]
    guard_path=DATA.parent/'guard_many_results.json'
    if guard_path.exists():
        raw=guard_path.read_bytes()
        report['sources']['many_hole_guards']={'path':str(guard_path),'sha256':hashlib.sha256(raw).hexdigest()}
        for guard in json.loads(raw):
            new=guard['new_result']
            old=banks['manyholes'][new['id']]
            check_record(new)
            old_mesh=np.load(old['artifact'])
            new_mesh=np.load(new['artifact'])
            for key in ['p','t','interior']:
                assert np.array_equal(old_mesh[key],new_mesh[key])
            changes=np.asarray(new['eigenvalues'][:256])/old['eigenvalues']-1
            assert np.max(abs(changes-np.asarray(guard['prefix_relative_changes'])))<1e-15
            report['many_hole_guard_checks'].append({
                'id':new['id'], 'identical_mesh_verified':True,
                'original_count':256,'guard_count':512,
                'maximum_relative_prefix_change':float(max(abs(changes))),
            })
    (HERE/'followup_results.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({
        'records':{p:report['sources'][p]['successful'] for p in banks},
        'refined_geometry_checks':len(report['refined_geometry_audits']),
        'minimum_refined_triangle_hole_clearance':min(x['minimum_triangle_hole_clearance'] for x in report['refined_geometry_audits']),
        'best_ratios':{p:min(x['best_ratio'] for x in report['record_summaries'][p]) for p in banks},
    }), flush=True)


if __name__ == '__main__':
    main()
