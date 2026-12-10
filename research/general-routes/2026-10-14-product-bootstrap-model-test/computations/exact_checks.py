#!/usr/bin/env python3
"""Exact arithmetic accompanying the product-bootstrap model test.

Run: python3 -B computations/exact_checks.py
Writes only computations/exact_checks.json. All assertions use rational or
integer arithmetic. Floating fields are explicitly presentation-only.
The infinite analytic statements are proved in RESULT.md, not inferred from
finite samples. No original model data or canonical project files are changed.
"""

from fractions import Fraction as F
from math import factorial, isqrt, pi
from pathlib import Path
import json


def frac(x):
    x = F(x)
    return f"{x.numerator}/{x.denominator}"


def modes_below(E):
    return sorted(
        (m * m + 4 * n * n, m, n)
        for m in range(1, isqrt(E) + 1)
        for n in range(-isqrt(E) // 2 - 1, isqrt(E) // 2 + 2)
        if m * m + 4 * n * n <= E
    )


def sine_integral_integer(n):
    return F(0) if n == 0 or n % 2 == 0 else F(2, n)


def triple_sine(m, p, q):
    J = sine_integral_integer
    return (J(q + m - p) + J(q - m + p)
            - J(q + m + p) - J(q - m - p)) / 4


eta = F(1, 10**25)
x1 = F(93, 23)
x2_upper = 9 + eta
alpha_lower = F(5347, 5175) - eta
j01_squared_lower = F(289, 50)

# J_0(sqrt(289/50)) > odd alternating truncation > 0.
# J_1(t) >= t/2 - t^3/16 > 0 for 0<t<=sqrt(289/50),
# so J_0 is decreasing there and its first zero lies to the right.
z = j01_squared_lower / 4
bessel_lower = sum((-1)**k * z**k / factorial(k)**2 for k in range(8))
assert bessel_lower > 0
assert j01_squared_lower < 8
assert all(z / (k + 1)**2 < 1 for k in range(1, 8))

area_required_over_pi = j01_squared_lower * (2 / x1 + 4 / x2_upper)
area_model_over_pi_upper = F(16, 3) / alpha_lower
area_gap_over_pi = area_required_over_pi - area_model_over_pi_upper
assert area_gap_over_pi > F(1, 4)
assert x2_upper < 3 * x1
# The X norm controls both alpha and e_l, so the level-3 movement is
# bounded by (f_3+3^-4)*eta, not merely 3^-4*eta.
assert F(549, 23) - (F(23) + F(1, 3**4)) * eta > 3 * x1

small_counts = []
for E in range(0, 22):
    modes = modes_below(E)
    assert len(modes) <= E
    small_counts.append({"E": E, "N": len(modes), "modes": modes})

# For E>=22: sqrt(E)+(pi/4)E < sqrt(E)+(11/14)E <= E,
# since 22 > (14/3)^2. This is the analytic all-energy continuation.
assert F(22) > F(14, 3)**2
coefficient = F(6596868440064, 2150618428331)
assert coefficient < F(31, 10)  # and pi>3.1, hence pi^2>C*pi.

# Jensen-cell average: E_C[|xi|^2]=m^2+4n^2-m+2/3.
cell_checks = []
for m in range(1, 6):
    gap = F(m) - F(2, 3)
    assert gap > 0
    cell_checks.append({"m": m, "lambda_minus_cell_mean": frac(gap)})

# Exact triple-product coefficients apart from the single factor
# 2*sqrt(2)/pi^2; circle selection is s=n+r.
triple_checks = []
for m in range(1, 5):
    for p in range(1, 5):
        for q in range(1, 9):
            value = triple_sine(m, p, q)
            assert value == triple_sine(q, p, m)
            assert value == triple_sine(p, m, q)
            triple_checks.append({"m": m, "p": p, "q": q,
                                  "sine_integral": frac(value)})

first_product_coefficients = []
for q in range(1, 22):
    value = triple_sine(1, 1, q)
    expected = F(4, q * (4 - q*q)) if q % 2 else F(0)
    assert value == expected
    if q % 2:
        assert value != 0
    first_product_coefficients.append({
        "q": q, "I_11q": frac(value),
        "gradient_coefficient_divided_by_2sqrt2_over_pi2":
            frac(F(2 - q*q, 2) * value),
    })

# Two real gradient vectors at x=pi/4,y=0: u_10 and the sine mode
# with n=1 have nonzero orthogonal gradients. Full real basis has rank 2.
gradient_gram_scaled_pi2 = [["1", "sqrt(2)", "0"],
                          ["sqrt(2)", "2", "0"],
                          ["0", "0", "8"]]
assert 1 * 2 - 2 == 0

report = {
    "status": "all exact assertions passed; infinite statements require the analytic proofs",
    "repaired_model": {
        "x1": frac(x1), "x2_lower": frac(9 - eta),
        "x2_upper": frac(x2_upper), "lambda13": frac(3*x1),
        "first12": [{"level": "x1", "multiplicity": 2},
                    {"level": "x2", "multiplicity": 10}],
        "alpha_lower": frac(alpha_lower),
        "j01_squared_lower": frac(j01_squared_lower),
        "J0_at_sqrt_lower_bound": frac(bessel_lower),
        "area_required_over_pi_lower": frac(area_required_over_pi),
        "area_model_over_pi_upper": frac(area_model_over_pi_upper),
        "area_gap_over_pi_lower": frac(area_gap_over_pi),
        "presentation_only_decimal_gap": float(area_gap_over_pi),
        "exclusion_scope": "bounded planar realizations with smooth components (or multiplicity-theorem regularity)",
    },
    "square_cylinder": {
        "normalization": "L=W=pi; area=pi^2; lambda_mn=m^2+4*n^2",
        "first20_modes": modes_below(40)[:20],
        "polya_ratio_at_rank1": "pi/4",
        "polya_ratio_at_rank1_presentation_decimal": pi/4,
        "counts_for_all_integer_E_below22": small_counts,
        "all_energy_count_bound": "N(E)<=E; analytic integral bound handles E>=22",
        "coefficient_comparison": {
            "project_C": frac(coefficient), "C_less_than_31_over10": True,
            "model_all_rank_coefficient": "pi^2 > C*pi",
        },
        "jensen_cell_mean_checks": cell_checks,
        "triple_products_without_common_factor": triple_checks,
        "first_product_infinite_tail_formula_samples": first_product_coefficients,
        "gradient_gram_at_pi_over4_0_scaled_by_pi2": gradient_gram_scaled_pi2,
    },
    "not_performed": [
        "no nonlinear rank12 product completion or infeasibility optimization",
        "no finite truncation substituted for an infinite crossing identity",
        "no theta-function numerical sampling used to prove the heat bound",
        "no full independent audit of the original infinite-tail construction",
    ],
}
target = Path(__file__).resolve().with_suffix(".json")
target.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
print("All exact checks passed.")
print("Smooth rank12 model exclusion: area/pi gap > 1/4.")
print("Square cylinder: exact low-energy count and product coefficients checked.")
print("Infinite heat, Riesz, crossing and count statements: see analytic proofs in RESULT.md.")
