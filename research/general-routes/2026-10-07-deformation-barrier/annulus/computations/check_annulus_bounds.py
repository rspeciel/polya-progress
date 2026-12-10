#!/usr/bin/env python3
"""Exact arithmetic consequences of the annulus trial bounds; no spectral solver.

Run with python3 -B and capture stdout to replay or replace the JSON receipt.
The analytic inputs, including pi**2 < 10, are justified in ../RESULT.md.
"""
import json
from fractions import Fraction


def record(m):
    a, b = Fraction(1), Fraction(4)
    n = m**3
    delta = b / m**2
    assert 0 < delta <= min(b - a, b / 2)
    # K=(4*pi**2+2)/b < 42/b, using pi**2 < 10.
    k_upper = Fraction(42) / b
    excess_upper = k_upper * m**4
    e_upper = Fraction(n**2) / b + excess_upper
    derivative_lower = Fraction(2 * n**2) / b**2 - 2 * excess_upper / a
    ratio_lower = derivative_lower / e_upper
    claimed = Fraction(m**2 - 168, 2 * m**2 + 84)
    assert derivative_lower > 0
    assert ratio_lower == claimed
    return {
        'M': m,
        'angular_frequency_n': n,
        'trial_width': str(delta),
        'eigenvalue_strict_upper_bound': str(e_upper),
        'branch_derivative_strict_lower_bound': str(derivative_lower),
        'relative_branch_derivative_strict_lower_bound': str(ratio_lower),
    }


rows = [record(m) for m in (16, 32, 64)]
assert [r['relative_branch_derivative_strict_lower_bound'] for r in rows] == [
    '22/149', '214/533', '982/2069'
]
print(json.dumps({
    'status': 'passed',
    'arithmetic': 'exact rational',
    'scope': 'algebraic consequences of analytic bounds; no eigenvalues computed',
    'annulus_squared_radii': [1, 4],
    'flow_squared_radius_rate': -2,
    'rows': rows,
}, indent=2))
