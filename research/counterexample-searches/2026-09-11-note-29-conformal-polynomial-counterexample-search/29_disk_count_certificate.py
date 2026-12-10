#!/usr/bin/env python3
"""Exact disk count and conformal-domain exclusions from Note 29.

Uses only integers and fractions.  No Bessel library, numerical roots, or
floating-point sign decision is used.  Writes no files.  The accompanying
note proves the Sturm spacing and high-angular-order cutoff used here.
Reconstructed from the recorded numerical results and rerun when the notes were prepared.
"""
import json
from fractions import Fraction as F


def bessel_sign(order, energy, terms):
    """Sign of order! (2/sqrt(E))**order J_order(sqrt(E))."""
    term = total = F(1)
    for j in range(1, terms + 1):
        term *= -energy / (4 * j * (order + j))
        total += term
    ratio = energy / (4 * (terms + 1) * (order + terms + 1))
    assert 0 < ratio < 1  # all subsequent absolute ratios decrease
    following = -term * ratio
    lower, upper = sorted((total, total + following))
    assert lower > 0 or upper < 0, (order, energy, terms)
    return 1 if lower > 0 else -1


def count(energy, terms):
    assert F(19**2) < energy < F(20**2)
    points = [F(x*x) for x in range(1, 20)] + [energy]
    rows, counts = [], []
    for order in range(20):
        signs = [1] + [bessel_sign(order, E, terms) for E in points]
        rows.append(signs)
        counts.append(sum(a != b for a, b in zip(signs, signs[1:])))
    return counts[0] + 2 * sum(counts[1:]), counts, rows


def run():
    expected = [6, 5, 5, 4, 4, 4, 3, 3, 2, 2, 2, 1, 1, 1, 1, 0, 0, 0, 0, 0]
    stages = []
    for E in [F(370), F(376), F(3767, 10)]:
        n, counts, signs = count(E, 80)
        n2, counts2, signs2 = count(E, 160)
        assert (n, counts, signs) == (n2, counts2, signs2)
        assert n == 82 and counts == expected
        stages.append({"energy": str(E), "count": n,
                       "radial_counts": counts, "sign_rows": signs})
    E = F(3767, 10)
    c = F(47, 100)
    single = E / 332 * (1 + c*c/7) / (1 + c/7)**2
    assert single == F(1904079121, 1852589880) and single > 1
    endpoint = F(3, 4)
    difference = E*(1 + endpoint**2/7) - 332*(1 + endpoint/7)**2
    assert difference == F(129, 7840) and difference > 0
    # D'(c) is increasing and still negative at 1, hence D decreases on [0,1].
    derivative_at_one = -F(664, 7) + 2*F(23049, 490)
    assert derivative_at_one < 0
    two = E / 332 * (1 + c*c/7 + F(1, 10)**2/10) / (1 + c/7 + F(1, 100))**2
    assert two == F(1905924951, 1887473120) and two > 1
    result = {"arithmetic": "exact rational", "terms_checked": [80, 160],
              "stages": stages, "rank": 83,
              "single_frequency_lower_ratio": str(single),
              "amplitude_interval": ["0", "3/4"],
              "endpoint_difference": str(difference),
              "two_frequency_lower_ratio": str(two)}
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    run()
