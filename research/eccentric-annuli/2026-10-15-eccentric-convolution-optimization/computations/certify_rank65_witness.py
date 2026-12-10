#!/usr/bin/env python3
"""Arb certificate for the rank-65 convolution witness and shift obstruction.

All sign decisions use enclosing balls or rational arithmetic.  The report
supplies the operator comparison, the two infinite-tail arguments, and the
Sturm completeness argument for the fresh disk counts.
"""
import hashlib
import json
from fractions import Fraction as F
from pathlib import Path
from flint import arb, ctx

ctx.prec = 256
HERE = Path(__file__).resolve().parent


def ball(q):
    q = F(q)
    return arb(q.numerator)/q.denominator


def sign(x):
    if x > 0:
        return 1
    if x < 0:
        return -1
    raise AssertionError(('undecided sign', str(x)))


rank, radius = 65, F(98, 125)
energy = F(4*rank)/(1-radius*radius)
assert energy == F(4062500, 6021)
inner_energy = energy*radius*radius
k, mu = ball(energy).sqrt(), ball(inner_energy).sqrt()
assert 25 < k < 26 and 20 < mu < 21
a, b, epsilon, gamma = F(19, 8), F(9, 7), F(1, 500), F(1800)
cutoff = 32
assert 2*b*b/gamma < epsilon
ratios, js, ys = {}, {}, {}
for name, t in [('outer', k), ('inner', mu)]:
    js[name] = [t.bessel_j(m) for m in range(63)]
    ys[name] = [t.bessel_y(m) for m in range(63)]
    assert all(not z.contains(0) for z in js[name])
    ratios[name] = [y/j for y, j in zip(ys[name], js[name])]
assert ratios['outer'][33] < -1801
assert ratios['inner'][33] < -1801
assert ball(-1801-a+2*b) < ball(-gamma)


def tridiagonal_pivots(name, correction):
    pivots = []
    for m in range(-cutoff, cutoff+1):
        pivot = ratios[name][abs(m)]-ball(a)+ball(correction)
        if pivots:
            pivot -= ball(b*b)/pivots[-1]
        sign(pivot)
        pivots.append(pivot)
    return pivots


inertias, pivots = {}, {}
for name, expected in [('outer', 6), ('inner', 9)]:
    for safety in [F(0), epsilon]:
        key = name+'_'+str(safety)
        pp = tridiagonal_pivots(name, safety)
        count = sum(sign(p) > 0 for p in pp)
        assert count == expected
        inertias[key] = count
        pivots[key] = [str(p) for p in pp]

# Scalar optimization on |m|<=32.  Equal +/-m entries are one event with
# multiplicity two.  A midpoint only proposes the order; every strict
# comparison in the proposed ordering is subsequently validated with balls.
events = [(ratios[name][m], name, m, 1 if m == 0 else 2)
          for name in ['inner', 'outer'] for m in range(cutoff+1)]
events.sort(key=lambda row: float(row[0].mid()))
assert all(events[j][0] < events[j+1][0] for j in range(len(events)-1))
gain = best = 0
ordered_events = []
for value, name, m, multiplicity in events:
    gain += multiplicity if name == 'outer' else -multiplicity
    best = max(best, gain)
    ordered_events.append(dict(side=name, order=m, ratio=str(value),
                               multiplicity=multiplicity, gain_above=gain))
assert gain == 0 and best == 2
scalar_at_one = sum((1 if m == 0 else 2)
                    * ((sign(ratios['inner'][m]-1)+1)//2
                       -(sign(ratios['outer'][m]-1)+1)//2)
                    for m in range(cutoff+1))
assert scalar_at_one == 2

# Shift U and identity: the following finite decisions combine with the
# analytic order/frequency and ratio-growth tails in the report.
shift_positive = []
concentric_positive = []
for m in range(-60, 61):
    shifted = ratios['inner'][abs(m)]-ratios['outer'][abs(m+1)]
    centered = ratios['inner'][abs(m)]-ratios['outer'][abs(m)]
    if sign(shifted) > 0:
        shift_positive.append(m)
    if sign(centered) > 0:
        concentric_positive.append(m)
assert len(shift_positive) == 18
assert len(concentric_positive) == 25
for name in ['inner', 'outer']:
    assert ys[name][59] < 0 and ys[name][60] < 0
    assert ys[name][60]/ys[name][59] > 1
assert -ratios['inner'][60] > -ratios['outer'][61]
growth_ratio_lower = F(99*101, 122*124)
assert growth_ratio_lower > radius*radius

# Fresh disk counts on a mesh of step at most one.  The project report
# explains first-root and zero-spacing completeness; no root catalog is read.
disk_count_rows = {}
disk_counts = {}
for name, t in [('outer', k), ('inner', mu)]:
    rows = []
    count = 0
    for m in range(26):
        if m >= 1 and t < m:
            rows.append(dict(order=m, zeros=0, mesh=[]))
            continue
        left = F(2 if m == 0 else m)
        assert ball(left) < t
        previous = sign(ball(left).bessel_j(m))
        assert previous == 1
        mesh = [dict(x=str(left), sign=previous)]
        zeros = 0
        while ball(left+1) < t:
            left += 1
            current = sign(ball(left).bessel_j(m))
            zeros += current != previous
            previous = current
            mesh.append(dict(x=str(left), sign=current))
        current = sign(js[name][m])
        zeros += current != previous
        mesh.append(dict(x=name+'_frequency', sign=current))
        count += zeros*(1 if m == 0 else 2)
        rows.append(dict(order=m, zeros=zeros, mesh=mesh))
    disk_counts[name] = count
    disk_count_rows[name] = rows
assert disk_counts['outer']-disk_counts['inner'] == 64

output = dict(
    status='passed exact rational and enclosing Arb certificate',
    precision_bits=ctx.prec, rank=rank, radius=str(radius), energy=str(energy),
    inner_energy=str(inner_energy), k=str(k), mu=str(mu),
    threshold=dict(a=str(a), b=str(b)), cutoff=cutoff,
    tail_gamma=str(gamma), schur_safety=str(epsilon),
    ratios={name:[str(q) for q in qq] for name,qq in ratios.items()},
    inertias=inertias, ldl_pivots=pivots,
    scalar_maximum=best, scalar_gain_at_one=scalar_at_one,
    scalar_ordered_events=ordered_events,
    shift_positive_orders=shift_positive,
    concentric_positive_orders=concentric_positive,
    shifted_tail_growth_ratio_lower=str(growth_ratio_lower),
    shifted_tail_base=dict(inner_R60=str(-ratios['inner'][60]),
                          outer_R61=str(-ratios['outer'][61])),
    disk_counts=disk_counts, disk_sturm_meshes=disk_count_rows,
    conclusions=dict(convolution_witness_gain=3, scalar_gain=2,
                     universal_convolution_upper=18, concentric_deficit=25,
                     uniform_eccentric_count_upper=61, concentric_count=39),
    script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    limits='Conditional on the analytic interface comparison, finite-band Schur complement, order/frequency and ratio-growth tail proofs, and Sturm completeness argument in RESULT.md. Not a full eccentric Pólya proof or formal verification.')
(HERE/'rank65_witness_certificate.json').write_text(json.dumps(output, indent=2)+'\n')
print(json.dumps({key:output[key] for key in ['status','precision_bits','disk_counts','inertias','conclusions']},indent=2))
