#!/usr/bin/env python3
"""Collect the smallest observed ratios without claiming global optimization."""
import csv
import json
import numpy as np
from annulus_baseline import HERE, summaries

def main():
    rows=[]
    for path in sorted(HERE.glob('spectrum_r*.npz')):
        data=np.load(path);rows.extend(summaries(float(data['r']),data['modes']))
    for item in json.loads((HERE/'optimized.json').read_text()):rows.extend(item['records'])
    dense=json.loads((HERE/'dense_cap256_summary.json').read_text())
    rows.extend(dense['rows']);rows.extend(dense['refinements'])
    result={'scope':'smallest observed values among broad grid, dense cap256 grid and local refinements; not global certificates',
            'dense_cap256_radius_count':dense['grid_count'],'caps':[]}
    for cap in [100,256,512,1000,2000]:
        selected=[s for s in rows if s['cap']==cap]
        result['caps'].append({'cap':cap,'best_with_disk_limit':min(selected,key=lambda s:s['ratio']),
            'best_positive_radius':min([s for s in selected if s['r']>0],key=lambda s:s['ratio']),
            'best_r_ge_0145':min([s for s in selected if s['r']>=.145],key=lambda s:s['ratio'])})
    (HERE/'combined_summary.json').write_text(json.dumps(result,indent=2)+'\n')
    with (HERE/'baseline_summary.csv').open('w',newline='') as stream:
        fields=['cap','r','k','ratio','relative_gap','deficit','lambda','m','n']
        writer=csv.DictWriter(stream,fieldnames=fields,extrasaction='ignore');writer.writeheader();writer.writerows(rows)
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()
