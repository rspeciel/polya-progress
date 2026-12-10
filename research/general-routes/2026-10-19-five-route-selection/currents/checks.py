"""Exact algebra checks and explicitly diagnostic samples for the current route.

Uses only the Python standard library. Run with python3 checks.py.
"""

from collections import defaultdict
from fractions import Fraction as F
import json
import math


def add(*polys):
    result = defaultdict(F)
    for poly in polys:
        for power, coefficient in poly.items():
            result[power] += coefficient
    return {p: c for p, c in result.items() if c}


def mul(p, q):
    result = defaultdict(F)
    for (a, s), c in p.items():
        for (b, t), d in q.items():
            result[a + b, s + t] += c * d
    return {p: c for p, c in result.items() if c}


def mon(a=0, s=0, c=1):
    return {(a, s): F(c)}


def remainder(a, s, m=3):
    return ((1 + s ** (m + 1) / a) / (1 + s**m)**2
            + (m - 1) * a**(m - 1) * (s - a) / (1 + a**m)**2
            - 1 / (1 + a**m))


one_a = add(mon(), mon(3))
one_s = add(mon(), mon(s=3))
numerator = add(
    mul(add(mon(1), mon(s=4)), mul(one_a, one_a)),
    mul(add(mon(3, 1, 2), mon(4, c=-2)), mul(one_s, one_s)),
    mul(add(mon(1, c=-1), mon(4, c=-1)), mul(one_s, one_s)),
)
polynomial = add(
    mon(3, 5, 2), mon(4, 4), mon(1, 4, -1), mon(2, 3, -2),
    mon(0, 2), mon(3, 2, 3), mon(4, 1, 2), mon(5), mon(2, c=-1),
)
square = add(mon(s=2), mon(1, 1, -2), mon(2))
assert numerator == mul(square, polynomial)

# First displayed square is expanded here to avoid Laurent polynomials.
completion = add(
    mon(3, 5, 2), mon(2, 3, -2), mon(1, 1, F(1, 2)),
    mon(4, 4), mon(1, 4, -1), mon(0, 2), mon(3, 2, 3),
    mon(4, 1, 2), mon(1, 1, -F(1, 2)), mon(5), mon(2, c=-1),
)
assert completion == polynomial
assert remainder(F(1, 3), F(3)) == -F(5, 49)
assert remainder(F(1), F(0), 4) == -F(1, 4)
assert F(2187, 256) + 2 == F(2699, 256)


def univariate_shift(poly, reverse_degree=None):
    result = defaultdict(F)
    for power, coefficient in poly.items():
        degree = power if reverse_degree is None else reverse_degree - power
        for k in range(degree + 1):
            result[k] += coefficient * math.comb(degree, k)
    return dict(result)


# These are finite exact regression checks, not the all-integer proof.
checked_orders = list(range(3, 41))
for m in checked_orders:
    c = m - 2
    q0 = add(mon(s=m + 1), mon(s=m, c=-2), mon(s=1, c=m - 1), mon(c=-c))
    q1 = add(mon(), mon(s=m + 1, c=2*m), mon(s=m, c=-2*m), mon(s=2*m, c=-1))
    q2 = add(mon(s=m + 1), mon(s=2*m, c=-m), mon(s=2*m + 1, c=m - 1))
    one_A = add(mon(), mon(1))
    one_Axm = add(mon(), mon(1, m))
    direct = add(
        mul(mul(one_A, one_A), add(mon(), mon(1, m + 1))),
        mul(add(mon(1, 1, m - 1), mon(1, c=-(m - 1))), mul(one_Axm, one_Axm)),
        mul(add(mon(c=-1), mon(1, c=-1)), mul(one_Axm, one_Axm)),
    )
    expected = add(mul(mon(1), q0), mul(mon(2), q1), mul(mon(3), q2))
    assert direct == expected
    p0 = add(q0, mul(mon(c=c), q1), mul(mon(c=c*c), q2))
    p1 = add(q1, mul(mon(c=2*c), q2))
    for poly in (p0, p1, q2):
        univariate = {j: v for (i, j), v in poly.items()}
        assert all(i == 0 for i, j in poly)
        for reverse_degree in (None, 2*m + 1):
            coefficients = univariate_shift(univariate, reverse_degree)
            assert all(value >= 0 for value in coefficients.values())
    L = F(m - 1) + F(3**(m + 1) * m**m, (m + 1)**(m + 1))
    conservative_row_bound = L * F(1, m**(2*m)) + F(1, 3*m)
    assert conservative_row_bound < F(1, 2*m)

# These samples do not certify continuum statements; proofs are in RESULT.md.
minimum_exterior = min(
    remainder(a, s)
    for a in (1., 1.01, 1.2, 2., 10., 100.)
    for s in (0., .01, .1, .5, 1., 2., 5., 10., 100., 1000.)
)
asymptotic_samples = []
for a in (1e-2, 1e-3, 1e-4, 1e-5):
    s = math.sqrt(3 / a)
    mass = a / s
    negative = ((1 - mass) * max(0, -remainder(a, 0.))
                + mass * max(0, -remainder(a, s)))
    asymptotic_samples.append({"a": a, "negative_over_a_1_5": negative / a**1.5})

print(json.dumps({
    "exact_factorization": True,
    "exact_square_completion": True,
    "R3_one_third_three": "-5/49",
    "R4_one_zero": "-1/4",
    "low_energy_coefficient": "2699/256",
    "high_momentum_coefficient": "3*sqrt(6)/8",
    "all_integer_identity_exact_regression_orders": checked_orders,
    "all_integer_shift_and_reverse_coefficient_regressions": True,
    "eta_m_inverse_square_low_mode_bound_regressions": True,
    "diagnostic_exterior_grid_minimum": minimum_exterior,
    "diagnostic_asymptotic_samples": asymptotic_samples,
    "scalar_row_optimal_asymptotic_coefficient": 2 / (3 * math.sqrt(3)),
}, indent=2))
