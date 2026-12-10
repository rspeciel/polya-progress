#!/usr/bin/env python3
"""Independent physical-coordinate P2 checks for eccentric-annulus spectra.

Uses the audited polygon-subdomain implementation by import, never edits it.
All values are floating conforming Ritz diagnostics, not interval bounds.
"""
import argparse
import hashlib
import importlib.util
import json
import platform
from pathlib import Path
import sys

import numpy as np
import scipy
import skfem
import triangle

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT.parent / 'circular-holes/2026-10-14-high-perimeter-circular-search/computations/circular_fem.py'
spec = importlib.util.spec_from_file_location('circular_fem', SOURCE)
fem = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fem)


def containment(meshfile, r, d):
    arrays = np.load(meshfile)
    p, tri = arrays['p'].T, arrays['t'].T
    v = p[tri]
    q = np.array([d, 0.])
    edge = np.roll(v, -1, axis=1) - v
    rel = q - v
    cross = edge[:, :, 0] * rel[:, :, 1] - edge[:, :, 1] * rel[:, :, 0]
    inside = np.logical_or(np.all(cross >= 0, axis=1), np.all(cross <= 0, axis=1))
    alpha = np.clip(np.sum(rel * edge, axis=2) / np.sum(edge * edge, axis=2), 0, 1)
    nearest = v + alpha[:, :, None] * edge
    distance = np.linalg.norm(nearest - q, axis=2).min(axis=1)
    distance[inside] = 0
    out = {'max_outer_vertex_radius': float(np.linalg.norm(p, axis=1).max()),
           'min_triangle_to_hole_center': float(distance.min()),
           'minimum_hole_clearance': float(distance.min()-r),
           'triangle_count': len(tri)}
    assert out['max_outer_vertex_radius'] <= 1 + 1e-12
    assert out['minimum_hole_clearance'] >= -1e-12
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--cases', required=True)
    parser.add_argument('--tag', required=True)
    parser.add_argument('--count', type=int, default=320)
    parser.add_argument('--reported', type=int, default=256)
    parser.add_argument('--area', type=float, default=.0007)
    parser.add_argument('--level', type=int, default=1)
    args = parser.parse_args()
    data = Path(__file__).resolve().parent / 'data'
    cases = json.loads(Path(args.cases).read_text())
    env = {'arguments': vars(args), 'python': platform.python_version(),
           'numpy': np.__version__, 'scipy': scipy.__version__,
           'scikit-fem': skfem.__version__, 'triangle': triangle.__version__,
           'source': str(SOURCE), 'source_sha256': hashlib.sha256(SOURCE.read_bytes()).hexdigest()}
    (data / f'{args.tag}_environment.json').write_text(json.dumps(env, indent=2))
    for case in cases:
        r, eta = case['r'], case['eta']
        d = eta*(1-r)
        c = {'id':case['id'], 'radii':[r], 'centers':[[d, 0.]]}
        out = fem.solve(c, data, args.tag+'_'+case['id'], count=args.count,
                        max_area=args.area*(1-r*r), level=args.level)
        ratios = np.array(out['ratios'][:args.reported])
        rank = int(np.argmin(ratios))+1
        out.update({'r':r, 'd':d, 'eta':eta, 'reported_count':args.reported,
                    'reported_best_rank':rank, 'reported_best_ratio':float(ratios[rank-1]),
                    'containment_check':containment(out['artifact'],r,d)})
        with (data/f'{args.tag}_results.jsonl').open('a') as f:
            f.write(json.dumps(out,default=lambda x:x.item())+'\n')
        print(json.dumps({k:out[k] for k in ['id','r','eta','reported_best_rank','reported_best_ratio','elapsed_seconds']}),flush=True)


if __name__ == '__main__':
    main()
