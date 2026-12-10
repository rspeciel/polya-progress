#!/usr/bin/env python3
"""Seed more numerous, well-separated holes; exact sign checks on JSON decimals."""
import json
import math
import random
from fractions import Fraction
from pathlib import Path


def verify(row):
    centers = [[Fraction(str(x)) for x in c] for c in row['centers']]
    radii = [Fraction(str(r)) for r in row['radii']]
    assert 1 - sum(r*r for r in radii) > 0
    for i, (c, r) in enumerate(zip(centers, radii)):
        assert 0 < r < 1 and sum(x*x for x in c) < (1-r)**2
        for d, s in zip(centers[:i], radii[:i]):
            assert sum((x-y)**2 for x, y in zip(c, d)) > (r+s)**2


def run():
    rng = random.Random(2026101471)
    rows = []
    for level in [4, 5, 6]:
        indices = [(i, j) for i in range(-level, level+1)
                   for j in range(-level, level+1) if abs(i+j) <= level]
        scale = 2/(2*level+1)
        base = [[scale*(i+j/2), scale*math.sqrt(3)*j/2] for i,j in indices]
        for filling, perturbed in [(.35, False), (.55, False), (.75, False), (.55, True)]:
            centers = [c[:] for c in base]
            radii = [filling/(2*level+1)]*len(base)
            if perturbed:
                for c in centers:
                    angle = 2*math.pi*rng.random()
                    shift = .2*(1-filling)/(2*level+1)
                    c[0] += shift*math.cos(angle)
                    c[1] += shift*math.sin(angle)
                radii = [r*(1-.2*rng.random()) for r in radii]
            row = {'id': f'manyhex_l{level}_f{filling:.2f}_perturb{int(perturbed)}',
                   'family': 'many_hex', 'centers': centers, 'radii': radii,
                   'generation_seed': 2026101471,
                   'sum_r': sum(radii), 'area_fraction': 1-sum(r*r for r in radii)}
            verify(row)
            row['exact_rational_decimal_geometry_verified'] = True
            rows.append(row)
    path = Path(__file__).resolve().parent/'many_holes_candidates.json'
    path.write_text(json.dumps(rows, indent=2)+'\n')
    print(json.dumps({'configurations': len(rows), 'max_holes': max(len(r['radii']) for r in rows),
                      'max_perimeter_ratio': max(r['sum_r'] for r in rows),
                      'all_exact_geometry_checks_passed': True}))


if __name__ == '__main__':
    run()
