#!/usr/bin/env python3
"""Aggregate retained search receipts; does not rerun spectral calculations."""
import argparse
import csv
import hashlib
import json
from pathlib import Path


def read_rows(path):
    if not path.exists():
        return []
    return [json.loads(line) for line in path.read_text().splitlines() if line.strip()]


def compact(row):
    fields = ['id', 'tag', 'holes', 'area_fraction', 'perimeter_ratio',
              'outer_gap', 'pair_gap', 'requested_count', 'best_rank',
              'best_ratio', 'best_count_defect', 'max_relative_residual',
              'mass_gram_error', 'free_dofs', 'elapsed_seconds', 'artifact']
    return {key: row.get(key) for key in fields}


def summary(rows):
    good = [row for row in rows if 'best_ratio' in row]
    result = {'successful_evaluations': len(good),
              'errors': [row for row in rows if 'best_ratio' not in row]}
    if not good:
        return result
    result.update({
        'distinct_ids': len(set(row['id'] for row in good)),
        'hole_range': [min(row['holes'] for row in good), max(row['holes'] for row in good)],
        'perimeter_range': [min(row['perimeter_ratio'] for row in good),
                            max(row['perimeter_ratio'] for row in good)],
        'all_saved_modes_above_one': all(min(row['ratios']) > 1 for row in good),
        'max_relative_residual': max(row['max_relative_residual'] for row in good),
        'max_mass_gram_error': max(row['mass_gram_error'] for row in good),
        'total_saved_modes': sum(len(row['eigenvalues']) for row in good),
        'elapsed_solver_seconds': sum(row['elapsed_seconds'] for row in good),
    })
    result['perimeter_strata'] = {}
    for floor in [0, 1, 2, 3, 4, 5]:
        selected = [row for row in good if row['perimeter_ratio'] >= floor]
        if not selected:
            continue
        entry = {'evaluations': len(selected),
                 'minimum_ratio': compact(min(selected, key=lambda row: row['best_ratio'])),
                 'rank_bands': {}}
        for lo, hi in [(3, 16), (17, 64), (65, 160), (161, 512)]:
            choices = []
            for row in selected:
                stop = min(hi, len(row['ratios']))
                if stop < lo:
                    continue
                rank = min(range(lo, stop + 1), key=lambda k: row['ratios'][k-1])
                choices.append({'id': row['id'], 'rank': rank,
                                'ratio': row['ratios'][rank-1],
                                'count_defect': rank*(row['ratios'][rank-1]-1)})
            if choices:
                entry['rank_bands'][f'{lo}-{hi}'] = min(choices, key=lambda x: x['ratio'])
        result['perimeter_strata'][str(floor)] = entry
    return result


def run(out):
    base = Path(__file__).resolve().parent
    out.mkdir(parents=True, exist_ok=True)
    receipts = {tag: read_rows(base/'data'/f'{tag}_results.jsonl')
                for tag in ['control_fixed', 'broad', 'perimeter', 'highrank', 'manyholes', 'refined']}
    result = {tag: summary(rows) for tag, rows in receipts.items()}
    result['source_sha256'] = hashlib.sha256((base/'circular_fem.py').read_bytes()).hexdigest()
    # Same rank comparisons distinguish resolution effects from extending the rank range.
    previous = {row['id']: row for tag in ['broad', 'perimeter']
                for row in receipts[tag] if 'best_ratio' in row}
    comparisons = []
    for row in receipts['highrank'] + receipts['refined']:
        old = previous.get(row['id'])
        if old is None or 'best_ratio' not in row:
            continue
        ranks = sorted(set([3, 16, 64, 126, 139, 160, old['best_rank']]))
        for k in ranks:
            if k > min(len(old['ratios']), len(row['ratios'])):
                continue
            comparisons.append({'id': row['id'], 'rank': k,
                                'previous_tag': old['tag'], 'new_tag': row['tag'],
                                'previous_ratio': old['ratios'][k-1],
                                'new_ratio': row['ratios'][k-1],
                                'relative_eigenvalue_change': row['eigenvalues'][k-1]/old['eigenvalues'][k-1]-1})
    result['same_rank_refinements'] = comparisons
    (out/'summary.json').write_text(json.dumps(result, indent=2)+'\n')
    compact_rows = [dict(batch=tag, **compact(row)) for tag, rows in receipts.items()
                    for row in rows if 'best_ratio' in row]
    if compact_rows:
        with (out/'spectral_summary.csv').open('w', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(compact_rows[0]))
            writer.writeheader()
            writer.writerows(compact_rows)
    print(json.dumps({tag: {key: val for key, val in data.items()
                           if key in ['successful_evaluations', 'errors', 'all_saved_modes_above_one']}
                      for tag, data in result.items() if isinstance(data, dict)}, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--out', type=Path, default=Path(__file__).resolve().parent)
    run(parser.parse_args().out)
