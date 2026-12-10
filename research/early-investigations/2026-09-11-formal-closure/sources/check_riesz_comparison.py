"""Exact rational checks for the written smooth-convex Riesz counterexample."""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import json

t0, t1 = F(11, 8), F(29, 8)
j0_lower = sum((-1) ** n * t0 ** n / factorial(n) ** 2 for n in range(4))
j0_upper = sum((-1) ** n * F(3, 2) ** n / factorial(n) ** 2 for n in range(5))
j1_lower = sum((-1) ** n * t1 ** n / (factorial(n) * factorial(n + 1))
               for n in range(6))
derivative_upper = -F(1, 6) + t1 ** 3 / 720
assert j0_lower == F(469, 18432) > 0
assert j0_upper == -F(23, 1024) < 0
assert j1_lower == F(12647491, 2831155200) > 0
assert derivative_upper == -F(37051, 368640) < 0
assert F(19, 6) ** 2 > 10
assert (1 + F(1, 256)) ** 256 > 2
rectangle_sum_upper = 2 * F(22, 7) * F(19, 6)
smooth_sum_upper = F(257, 256) * rectangle_sum_upper
margin = 20 - smooth_sum_upper
assert rectangle_sum_upper == F(418, 21)
assert margin == F(47, 2688) > 0
record = {
    "status": "PASS",
    "J0_lower_partial_sum": str(j0_lower),
    "J0_upper_partial_sum": str(j0_upper),
    "J1_lower_partial_sum": str(j1_lower),
    "J1_polynomial_derivative_upper": str(derivative_upper),
    "superellipse_exponent": 512,
    "root_bound_verified_by_exact_power": "2^(1/256) < 257/256",
    "smooth_domain_two_eigenvalue_sum_upper": str(smooth_sum_upper),
    "Riesz_comparison_reverse_margin": str(margin),
    "scope": "Exact finite rational checks; domain and infinite-series claims use the written analytic proof.",
}
Path(__file__).with_name("checks.json").write_text(json.dumps(record, indent=2) + "\n")
print(json.dumps(record, indent=2))
