#!/usr/bin/env python3
"""Exact finite algebra checks and nonvalidated rectangle spectral diagnostics.

Run from any directory; JSON is printed to stdout. No third-party dependencies.
The floating spectral experiment truncates at beta*(lambda-lambda_kmax)>=60.
That is a parameter choice, NOT a certified error bound for the reported signs.
"""

from fractions import Fraction as Q
from itertools import product
import json
import math


def elementary(weights):
    es = [Q(1)] + [Q(0)] * len(weights)
    for i, z in enumerate(weights):
        for k in range(i + 1, 0, -1):
            es[k] += z * es[k - 1]
    return es


def exact_checks():
    cases = 0
    for zs in product([Q(1, 2), Q(1), Q(2)], repeat=5):
        es = elementary(zs)
        ordered = sorted(zs, reverse=True)
        for k in range(1, 6):
            ratio = es[k] / es[k - 1]
            assert ordered[k - 1] / k <= ratio
            assert ratio <= sum(ordered[k - 1:])
            qs = []
            for j, z in enumerate(zs):
                sub = elementary(zs[:j] + zs[j + 1:])
                pk = z * sub[k - 1] / es[k]
                prev = Q(0) if k == 1 else z * sub[k - 2] / es[k - 1]
                qs.append(pk - prev)
            assert all(q >= 0 for q in qs)
            assert sum(qs) == 1
            cases += 1
    q = Q(1, 4)
    shifted_ratio = 1 - q * (1-q)**2
    shifted_derivative = -q * (1-q) * (1-3*q) / shifted_ratio
    assert shifted_ratio == Q(55, 64)
    assert shifted_derivative == -Q(3, 55)
    return {"arithmetic": "exact rational", "spectrum_index_cases": cases,
            "shifted_spectrum_ratio": str(shifted_ratio),
            "shifted_spectrum_derivative_over_c": str(shifted_derivative),
            "weights": ["1/2", "1", "2"], "dimension": 5,
            "checks": ["positive sensitivities", "sum of sensitivities = 1",
                       "both partition-ratio bounds"]}


def rectangle_modes(rectangles, limit):
    # Each rectangle is specified by its two actual side lengths.
    modes = []
    for a, b in rectangles:
        for n in range(1, math.floor(a * math.sqrt(limit) / math.pi) + 1):
            remaining = limit / math.pi**2 - (n / a)**2
            if remaining > 0:
                for m in range(1, math.floor(b * math.sqrt(remaining)) + 1):
                    modes.append(math.pi**2 * ((n / a)**2 + (m / b)**2))
    return sorted(modes)


def log_partition_energy(lambdas, beta, max_k):
    logs = [0.0] + [-math.inf] * max_k
    energies = [0.0] * (max_k + 1)
    for i, lam in enumerate(lambdas):
        for k in range(min(i + 1, max_k), 0, -1):
            left = logs[k]
            right = logs[k - 1] - beta * lam
            eright = energies[k - 1] + lam
            if left == -math.inf:
                logs[k], energies[k] = right, eright
            elif right != -math.inf:
                shift = max(left, right)
                wl, wr = math.exp(left - shift), math.exp(right - shift)
                logs[k] = shift + math.log(wl + wr)
                energies[k] = (wl * energies[k] + wr * eright) / (wl + wr)
    return logs, energies


def diagnostic():
    shapes = [("rectangle aspect " + str(a*a), [(a, 1/a)])
              for a in [0.1, 0.2, 0.5, 1.0]]
    shapes += [("three unequal disjoint rectangles", [(0.2, 1), (0.4, 1), (0.5, 0.8)]),
               ("two identical disjoint squares", [(2**-0.5, 2**-0.5)] * 2)]
    rows = []
    max_k = 8
    betas = [0.0005, 0.002, 0.01, 0.05, 0.2, 1.0, 5.0]
    for name, rectangles in shapes:
        area = sum(a*b for a, b in rectangles)
        c = 4 * math.pi / area
        # Certified bracketing is not claimed. This loop merely finds enough
        # exact-formula modes to set the finite experiment's cutoff.
        seed_limit = 100.0
        while len(rectangle_modes(rectangles, seed_limit)) < max_k:
            seed_limit *= 2
        kth = rectangle_modes(rectangles, seed_limit)[max_k - 1]
        for beta in betas:
            modes = rectangle_modes(rectangles, kth + 60 / beta)
            logs, energies = log_partition_energy(modes, beta, max_k)
            for k in range(1, max_k + 1):
                x = beta * c * k
                log_expm1 = x + math.log1p(-math.exp(-x))
                gap = logs[k - 1] - logs[k] - log_expm1
                derivative = energies[k] - energies[k - 1] - c*k / (-math.expm1(-x))
                rows.append({"shape": name, "area": area, "k": k, "beta": beta,
                             "modes": len(modes), "log_ratio_gap": gap,
                             "beta_derivative": derivative})
    return {"status": "floating diagnostic, not a certificate", "max_k": max_k,
            "betas": betas, "tail_cut_parameter": 60,
            "cases": len(rows), "minimum_gap_case": min(rows, key=lambda r:r["log_ratio_gap"]),
            "minimum_derivative_case": min(rows, key=lambda r:r["beta_derivative"]),
            "negative_derivative_cases": [r for r in rows if r["beta_derivative"] < -1e-7],
            "rows": rows}


if __name__ == "__main__":
    print(json.dumps({"exact": exact_checks(), "diagnostic": diagnostic()}, indent=2))
