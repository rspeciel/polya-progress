#!/usr/bin/env python3
"""Request extra Ritz vectors on two unchanged many-hole meshes."""
import json
from pathlib import Path
import numpy as np
from circular_fem import solve


def run():
    base = Path(__file__).resolve().parent
    rows = [json.loads(line) for line in (base/'data/manyholes_results.jsonl').read_text().splitlines()]
    selected = ['manyhex_l4_f0.75_perturb0', 'manyhex_l6_f0.75_perturb0']
    results = []
    for ident in selected:
        old = next(row for row in rows if row['id'] == ident)
        new = solve(old['geometry'], base/'data', f'guard512_{ident}', count=512,
                    max_area=old['max_area'], level=old['boundary_level'],
                    mesh_path=old['artifact'])
        changes = np.asarray(new['eigenvalues'][:256])/old['eigenvalues']-1
        first = np.asarray(new['ratios'][:256])
        rank = int(np.argmin(first[2:]))+3
        result = {'original_tag': old['tag'], 'original_requested_count': 256,
                  'larger_requested_count': 512,
                  'maximum_relative_prefix_change': float(max(abs(changes))),
                  'prefix_relative_changes': changes.tolist(),
                  'corrected_prefix_best_rank': rank,
                  'corrected_prefix_best_ratio': float(first[rank-1]),
                  'new_result': new,
                  'scope': 'Same-mesh floating prefix comparison, not a completeness certificate.'}
        results.append(result)
        (base/'guard_many_results.json').write_text(json.dumps(results, indent=2, default=lambda x:x.item())+'\n')
        print(json.dumps({key: result[key] for key in ['original_tag', 'maximum_relative_prefix_change',
                                                      'corrected_prefix_best_rank', 'corrected_prefix_best_ratio']}), flush=True)


if __name__ == '__main__':
    run()
