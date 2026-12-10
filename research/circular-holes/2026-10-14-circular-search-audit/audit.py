#!/usr/bin/env python3
"""Independent geometry replay and separated annulus numerical controls.

This is a floating-point audit, not an interval certificate.  The annulus
reference is computed from separated Bessel determinants, independently of FE.
"""
import os
for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ[name] = '1'
import importlib.util
import json
import math
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from scipy.special import jv, yv
from skfem import Basis, MeshTri, ElementTriP2

HERE = Path(__file__).resolve().parent
SEARCH = HERE.parent / '2026-10-14-high-perimeter-circular-search' / 'computations'
spec = importlib.util.spec_from_file_location('circular_fem_audited', SEARCH / 'circular_fem.py')
fem = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fem)


def annulus_spectrum(radius, count=80, cutoff=65., step=.08):
    # lambda >= m^2 for angular mode m, so m >= cutoff cannot contribute.
    # This sampled root enumeration is a numerical control, not certified.
    roots = []
    for m in range(math.ceil(cutoff)):
        def determinant(q):
            return jv(m, q)*yv(m, radius*q)-yv(m, q)*jv(m, radius*q)
        grid = np.arange(max(m, .001), cutoff + step, step)
        vals = determinant(grid)
        for lo, hi, flo, fhi in zip(grid[:-1], grid[1:], vals[:-1], vals[1:]):
            if flo*fhi < 0:
                z = brentq(determinant, lo, hi, xtol=2e-13)
                roots.extend([z*z]*(1 if m == 0 else 2))
    roots = np.sort(roots)
    assert len(roots) > count+20
    return roots[:count]


def geometry_audit(record):
    path = Path(record['artifact'])
    data = np.load(path)
    p, t = data['p'].T, data['t'].T
    tri = p[t]
    a, b, c = tri[:, 0], tri[:, 1], tri[:, 2]
    cross = lambda v, w: v[..., 0]*w[..., 1]-v[..., 1]*w[..., 0]
    area = abs(cross(b-a, c-a)).sum()/2
    max_radius = float(np.linalg.norm(p, axis=1).max())
    assert max_radius < 1
    clearances = []
    for center, radius in zip(record['geometry']['centers'], record['geometry']['radii']):
        center = np.asarray(center)
        signs = np.stack([cross(b-a, center-a), cross(c-b, center-b), cross(a-c, center-c)])
        inside = (np.all(signs >= 0, axis=0) | np.all(signs <= 0, axis=0))
        assert not np.any(inside), 'Hole center lies in a retained triangle.'
        distances = []
        for v, w in [(a, b), (b, c), (c, a)]:
            edge = w-v
            q = np.clip(np.sum((center-v)*edge, axis=1)/np.sum(edge*edge, axis=1), 0, 1)
            distances.append(np.linalg.norm(v+q[:, None]*edge-center, axis=1))
        clearance = float(np.min(distances)-radius)
        assert clearance > -2e-13, (record['id'], clearance)
        clearances.append(clearance)
    edges = np.sort(np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1)
    unique, multiplicity = np.unique(edges, axis=0, return_counts=True)
    assert np.max(multiplicity) <= 2
    boundary_edges = unique[multiplicity == 1]
    boundary_vertices, incidence = np.unique(boundary_edges.ravel(), return_counts=True)
    assert np.all(incidence == 2)
    basis = Basis(MeshTri(data['p'], data['t']), ElementTriP2(), intorder=4)
    expected_interior = np.setdiff1d(np.arange(basis.N), basis.get_dofs().all())
    assert np.array_equal(expected_interior, data['interior'])
    circle_area = math.pi*(1-sum(r*r for r in record['geometry']['radii']))
    assert area < circle_area
    return {
        'id': record['id'], 'artifact': str(path), 'triangles': len(t),
        'max_vertex_radius': max_radius,
        'minimum_triangle_hole_clearance': min(clearances) if clearances else None,
        'polygon_area': float(area), 'circle_area': circle_area,
        'boundary_edges': len(boundary_edges), 'boundary_vertices': len(boundary_vertices),
        'boundary_dofs_excluded': int(basis.N-len(expected_interior)),
        'triangle_containment_checked': True,
        'boundary_dofs_checked': True,
    }


def main():
    records = [json.loads(x) for x in (SEARCH/'data'/'broad_results.jsonl').read_text().splitlines()]
    records = [x for x in records if 'error' not in x]
    selected = sorted(records, key=lambda x: x['best_ratio'])[:3]
    selected.append(max(records, key=lambda x: x['perimeter_ratio']))
    selected = list({x['id']: x for x in selected}.values())
    geometry = [geometry_audit(x) for x in selected]
    controls = []
    for radius in [.35, .6]:
        config = {'id':f'annulus_r{radius}', 'centers':[[0., 0.]], 'radii':[radius]}
        result = fem.solve(config, HERE/'data', config['id'], count=80,
                           max_area=.0018, level=1)
        exact = annulus_spectrum(radius)
        repeat = annulus_spectrum(radius, step=.053)
        assert np.max(abs(exact-repeat)) < 1e-8
        relative = np.asarray(result['eigenvalues'])/exact-1
        assert relative.min() >= -1e-9
        controls.append({
            **result, 'reference_eigenvalues':exact.tolist(),
            'reference_scan_step':.08, 'reference_scan_repeat_step':.053,
            'reference_step_comparison_max':float(np.max(abs(exact-repeat))),
            'reference_relative_error_min':float(relative.min()),
            'reference_relative_error_max':float(relative.max()),
            'geometry_audit':geometry_audit(result),
        })
        print(json.dumps({k:controls[-1][k] for k in ['id','best_ratio','reference_relative_error_min','reference_relative_error_max','elapsed_seconds']}), flush=True)
    report = {'status':'floating independent audit; no interval certification',
              'geometry_audits':geometry,'annulus_controls':controls}
    (HERE/'audit_results.json').write_text(json.dumps(report, indent=2, default=lambda x:x.item())+'\n')
    print(json.dumps({'geometry_audits':geometry,'annulus_controls':len(controls)}), flush=True)


if __name__ == '__main__':
    main()
