#!/usr/bin/env python3
"""Floating diagnostic: scalar thresholds and convolution-shift upper bounds.

No omitted-tail, pole, or matrix-inertia decisions are certified here.
"""
import os
for var in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ[var] = '1'
import argparse
import json
import math
import time
from pathlib import Path
import numpy as np
from scipy.special import jv, yv
from scipy.linalg import eigvalsh

HERE = Path(__file__).resolve().parent


def phases(t, M):
    m = np.arange(M+1)
    J, Y = jv(m, t), yv(m, t)
    raw = np.arctan2(Y, J)
    raw = np.where(np.isfinite(raw), raw, -np.pi/2)
    theta = np.unwrap(raw[::-1])[::-1]
    assert J[-1] >= 0 and Y[-1] < 0
    assert abs(theta[-1]+np.pi/2) < .001
    return theta/np.pi+.5


def scalar_data(k, mu):
    M = math.ceil(k+20*k**(1/3)+30)
    outer, inner = phases(k, M), phases(mu, M)
    weights = np.r_[1, np.full(M, 2)]
    D = int(np.dot(np.floor(outer)-np.floor(inner), weights))
    points = np.r_[1-(outer-np.floor(outer)), 1-(inner-np.floor(inner))]
    changes = np.r_[weights, -weights]
    order = np.argsort(points, kind='stable')
    points, changes = points[order], changes[order]
    starts = np.r_[True, points[1:] != points[:-1]]
    points = points[starts]
    counts = D+np.cumsum(np.add.reduceat(changes, np.flatnonzero(starts)))
    eligible = (points > 1e-9) & (points < 1-1e-9)
    minimum = min(D, int(counts[eligible].min()))
    return D, minimum


def record(rank, radius, shifts=8):
    k = 2*math.sqrt(rank/(1-radius*radius))
    mu = radius*k
    D, minimum = scalar_data(k, mu)
    M = math.ceil(k+30)
    m = np.arange(-M, M+1)
    with np.errstate(over='ignore', invalid='ignore', divide='ignore'):
        inner = yv(abs(m), mu)/jv(abs(m), mu)
        upper = [int(np.count_nonzero(inner > yv(abs(m+s), k)/jv(abs(m+s), k)))
                 for s in range(shifts+1)]
    return dict(rank=rank, radius=float(radius), k=k, mu=mu,
                disk_difference=D, scalar_minimum=minimum,
                scalar_gain=D-minimum, required_gain=D-rank+1,
                concentric_index_upper=upper[0], shift_index_upper=min(upper),
                best_shift=int(np.argmin(upper)), shifts=upper, M=M)


def threshold_gain(inner, outer):
    vals = np.r_[inner, outer]
    changes = np.r_[-np.ones(len(inner), dtype=int), np.ones(len(outer), dtype=int)]
    order = np.argsort(vals)
    vals, changes = vals[order], changes[order]
    distinct = np.r_[True, vals[1:] != vals[:-1]]
    starts = np.flatnonzero(distinct)
    gain = np.cumsum(np.add.reduceat(changes, starts))
    vals = vals[starts]
    eligible = np.arange(len(vals)-1)
    best = int(eligible[np.argmax(gain[eligible])])
    return int(gain[best]), float((vals[best]+vals[best+1])/2), float(vals[best+1]-vals[best])


def polynomial_search(row, samples=300):
    rng = np.random.default_rng(15102026)
    k, mu = row['k'], row['mu']
    # Keep a generous negative angular buffer without gigantic far-tail entries.
    M = math.ceil(k+8*k**(1/3)+8)
    orders = np.arange(-M, M+1)
    with np.errstate(over='ignore', invalid='ignore', divide='ignore'):
        outer = yv(abs(orders), k)/jv(abs(orders), k)
        inner = yv(abs(orders), mu)/jv(abs(orders), mu)
    # Large negative diagonals are capped solely to condition this diagnostic.
    # A final witness must be freshly checked with an analytic infinite tail.
    cap = 1.e5
    outer, inner = np.maximum(outer, -cap), np.maximum(inner, -cap)
    best = dict(gain=row['scalar_gain'], coefficients=[], threshold=None)
    for it in range(samples):
        degree = 1+(it % 4)
        magnitude = 10**rng.uniform(-1.4, 1.4)
        coeff = rng.normal(size=degree)*magnitude/np.sqrt(np.arange(1, degree+1))
        C = np.zeros((len(orders), len(orders)))
        for j, c in enumerate(coeff, 1):
            C += np.diag(np.full(len(orders)-j, c), j)
            C += np.diag(np.full(len(orders)-j, c), -j)
        oi = eigvalsh(np.diag(outer)-C, check_finite=False)
        ii = eigvalsh(np.diag(inner)-C, check_finite=False)
        gain, threshold, gap = threshold_gain(ii, oi)
        if gain > best['gain'] or (gain == best['gain'] and gap > best.get('gap', 0)):
            best = dict(gain=gain, coefficients=coeff.tolist(), threshold=threshold,
                        gap=gap, M=M, diagonal_cap=cap, sample=it)
    return best


def run(grid, samples):
    started = time.time()
    rows = []
    for rank in [65, 66, 70, 80, 100, 200]:
        current = [record(rank, r) for r in np.linspace(.205, .99, grid)]
        rows += current
        worst = min(current, key=lambda a: (a['rank']-a['scalar_minimum'],
                                             a['shift_index_upper']-a['required_gain']))
        print('worst', worst, flush=True)
    interesting = sorted(rows, key=lambda a: (
        a['rank']-a['scalar_minimum'],
        a['shift_index_upper']-a['scalar_gain'],
        a['rank']))[:10]
    optimized = []
    for row in interesting:
        out = dict(row, polynomial_search=polynomial_search(row, samples))
        optimized.append(out)
        print('optimized', out, flush=True)
    data = dict(status='floating diagnostic only; no validated signs or tail completion',
                seed=15102026, grid=grid, samples_per_selected_point=samples,
                elapsed_seconds=time.time()-started, rows=rows, optimized=optimized)
    (HERE/'convolution_scan.json').write_text(json.dumps(data, indent=2)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--grid', type=int, default=161)
    parser.add_argument('--samples', type=int, default=200)
    args = parser.parse_args()
    run(args.grid, args.samples)
