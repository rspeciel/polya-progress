#!/usr/bin/env python3
"""Refine the final sweep minima, requesting extra vectors beyond report rank512."""
import json
import time
from pathlib import Path
import numpy as np
from circular_fem import solve


def run():
    base = Path(__file__).resolve().parent
    source = base/'data/perimeter_results.jsonl'
    while True:
        lines = source.read_text().splitlines()
        # Wait for the independently running sweep to finish its atomic receipts.
        try:
            rows = [json.loads(line) for line in lines]
        except json.JSONDecodeError:
            time.sleep(1)
            continue
        if len(rows) >= 601:
            break
        time.sleep(1)
    good = [row for row in rows if 'best_ratio' in row]
    chosen = {}
    for floor in [1, 2]:
        row = min((row for row in good if row['perimeter_ratio'] >= floor),
                  key=lambda row: row['best_ratio'])
        chosen[row['id']] = row
    (base/'refined_candidates.json').write_text(json.dumps([r['geometry'] for r in chosen.values()], indent=2)+'\n')
    for old in chosen.values():
        result = solve(old['geometry'], base/'data', 'refined640_'+old['id'],
                       count=640, max_area=.00035*old['area_fraction'], level=1)
        first = np.asarray(result['ratios'][:512])
        rank = int(np.argmin(first[2:]))+3
        result['reported_rank_limit'] = 512
        result['reported_best_rank'] = rank
        result['reported_best_ratio'] = float(first[rank-1])
        result['reported_count_defect'] = float((first[rank-1]-1)*rank)
        result['selection_parent_tag'] = old['tag']
        result['scope'] = 'Requested640; compare first512, with128 extra vectors; no completeness certificate.'
        with (base/'data/refined_results.jsonl').open('a') as stream:
            stream.write(json.dumps(result, default=lambda x:x.item())+'\n')
        print(json.dumps({key:result[key] for key in ['id','perimeter_ratio','reported_best_rank',
                                                    'reported_best_ratio','reported_count_defect']}), flush=True)


if __name__ == '__main__':
    run()
