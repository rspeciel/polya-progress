#!/usr/bin/env python3
"""Floating-point diagnostic of retained phases on exact integer-area shells.

Requires numpy and scipy. This is not interval certification. Terminal angular
decay and translation-weight normalization are recorded as diagnostics,
but scipy's Bessel evaluations have no rigorously certified rounding errors.
Run: python3 phase_stress.py
"""
from __future__ import annotations
import json
import math
from pathlib import Path
import time
import numpy as np
from scipy.special import jv, yv
from scipy.signal import correlate

HERE = Path(__file__).resolve().parent


def phase_data(t: float, extra: int = 0) -> dict:
    M = int(math.ceil(t + 16 * np.cbrt(t) + 80 + extra))
    order = np.arange(M + 1)
    J, Y = jv(order, t), yv(order, t)
    if not np.all(np.isfinite(J)) or not np.all(np.isfinite(Y)):
        raise ArithmeticError(f"Nonfinite Bessel data t={t}, M={M}")
    signs = np.sign(J)
    if np.any(signs == 0) or signs[-1] != 1:
        raise ArithmeticError(f"Unexpected zero / wrong terminal sign t={t}")
    # Interlacing gives the number of positive zeros of J_n below t from
    # sign changes as the order increases to the positive terminal tail.
    radial = np.zeros(M + 1, dtype=np.int64)
    radial[:-1] = np.cumsum((signs[:-1] != signs[1:])[::-1])[::-1]
    disk_count = int(radial[0] + 2 * radial[1:].sum())
    arg = np.arctan2(Y * signs, np.abs(J))
    f = 0.5 + arg / np.pi
    F = float(disk_count + f[0] + 2 * f[1:].sum())
    h = np.hypot(J, Y)
    a_positive = -2 * (J / h) ** 2 - 2j * (J / h) * (Y / h)
    a = np.concatenate((a_positive[:0:-1], a_positive))
    return dict(t=t, M=M, a=a, F=F, disk_count=disk_count,
                terminal_abs_a=float(abs(a_positive[-1])),
                outer_20_l1=float(2 * np.abs(a_positive[-20:]).sum()),
                min_abs_J_oscillatory=float(np.min(np.abs(J[:int(t)+1]))))


def shift_distances(outer: dict, inner: dict) -> tuple[np.ndarray, np.ndarray]:
    a, b = outer['a'], inner['a']
    cross = correlate(a, b, mode='full', method='fft')
    selfnorm = float(np.vdot(a, a).real + np.vdot(b, b).real)
    distance = selfnorm - 2 * cross.real
    L = outer['M'] + inner['M']
    shifts = np.arange(-L, L + 1)
    return shifts, distance


def weighted_H(x: float, shifts: np.ndarray, distance: np.ndarray) -> tuple[float,float]:
    if x == 0:
        return float(distance[len(distance)//2]), 0.0
    L = min(int(math.ceil(x + 16 * np.cbrt(x) + 80)), int(shifts[-1]))
    center = len(distance) // 2
    positive_weights = jv(np.arange(L+1), x) ** 2
    H = positive_weights[0] * distance[center]
    H += np.dot(positive_weights[1:], distance[center+1:center+L+1]
                + distance[center-L:center][::-1])
    deficit = float(1 - positive_weights[0] - 2 * positive_weights[1:].sum())
    return float(H), deficit


def shell(j: int, r: float, eta_values: list[float]) -> dict:
    k = 2 * math.sqrt(j / (1-r*r)); mu = r*k; delta=k-mu
    outer, inner = phase_data(k), phase_data(mu)
    shifts, distances = shift_distances(outer, inner)
    required = outer['F'] - inner['F'] - j
    worstshift = int(np.argmin(distances))
    rows=[]
    for eta in eta_values:
        H, tail_deficit = weighted_H(eta*delta, shifts, distances)
        rows.append(dict(eta=eta, x=eta*delta, H=H,
                         excess=required-H/(3*np.pi),
                         weight_sum_deficit=tail_deficit))
    return dict(j=j,r=r,k=k,mu=mu,delta=delta, disk_counts=[outer['disk_count'],inner['disk_count']],
                Fdifference=outer['F']-inner['F'],required=required,
                worstshift=int(shifts[worstshift]), shift_H=float(distances[worstshift]),
                shift_excess=float(required-distances[worstshift]/(3*np.pi)),
                samples=rows, weighted_max_excess=max(row['excess'] for row in rows),
                angular_cutoffs=[outer['M'],inner['M']],
                terminal_l1_20=[outer['outer_20_l1'],inner['outer_20_l1']],
                min_abs_J_oscillatory=[outer['min_abs_J_oscillatory'],inner['min_abs_J_oscillatory']])


def main():
    started=time.time()
    radii=[.205001,.2051,.206,.208,.21,.215,.22,.23,.24,.25,.27,.30,.35,.4,.5,.6,.7,.8,.81,.84,.85,.851,.86,.88,.9,.92,.95,.97,.98,.99,.995,.999,.9999]
    ranks=[65,66,80,100,128,256,512,513,600,1000,2000,2001,2100,2500,4000,8000,16000,32000]
    etas=np.linspace(0,1,41).tolist() # eta=1 is the continuous contact limit.
    rows=[]
    for r in radii:
        for j in ranks:
            if r<=.8 and j<=2000: continue
            if r<=.85 and j<=512: continue
            if 2*math.sqrt(j/(1-r*r))>30000: continue
            row=shell(j,r,etas); rows.append(row)
            if row['shift_excess']>=0 or row['weighted_max_excess']>=0:
                print(json.dumps({k:row[k] for k in ['j','r','k','delta','required','worstshift','shift_excess','weighted_max_excess']}),flush=True)
    result=dict(status='Floating-point diagnostics only; not a proof or a certified counterexample.',
                runtime_seconds=time.time()-started,
                eta_one='Boundary contact limit, not an admissible strict annulus.',
                accepted_explicit_coverage_excluded='r<=.205 all ranks; all r j<=64; r<=.8 j<=2000; r<=.85 j<=512.',
                rows=rows)
    (HERE/'scan.json').write_text(json.dumps(result,indent=2))
    summary=dict(shells=len(rows),samples=sum(len(row['samples']) for row in rows),
                 shift_failures=sum(row['shift_excess']>=0 for row in rows),
                 weighted_failures=sum(row['weighted_max_excess']>=0 for row in rows),
                 worst_shift=sorted(rows,key=lambda q:q['shift_excess'],reverse=True)[:15],
                 worst_weighted=sorted(rows,key=lambda q:q['weighted_max_excess'],reverse=True)[:15],
                 runtime_seconds=result['runtime_seconds'])
    (HERE/'summary.json').write_text(json.dumps(summary,indent=2))
    print(json.dumps({k:v for k,v in summary.items() if not k.startswith('worst_')},indent=2))

if __name__=='__main__': main()
