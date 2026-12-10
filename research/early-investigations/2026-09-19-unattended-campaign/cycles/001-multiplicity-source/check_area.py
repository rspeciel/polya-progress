"""Exact component-area arithmetic; not a continuum eigenvalue solver."""
from fractions import Fraction as F
from math import factorial
import json

L = F(93, 23)
E_upper = F(901, 100)
alpha_lower = F(103, 100)
zero_square_lower = F(23, 4)
t = zero_square_lower / 4
j0_lower = sum((-1)**k * t**k / F(factorial(k)**2) for k in range(10))
assert zero_square_lower < 8 and j0_lower > 0
area_lower = zero_square_lower * (1/L + 2/E_upper)
formal_upper = F(8, 3) / alpha_lower
assert area_lower > formal_upper
print(json.dumps({
    "arithmetic": "exact rational; multiplicity and component assumptions separate",
    "j0_lower_at_sqrt_23_over_4": str(j0_lower),
    "area_lower_over_r_pi": str(area_lower),
    "formal_area_upper_over_r_pi": str(formal_upper),
    "strict_gap_over_r_pi": str(area_lower-formal_upper),
    "area_ratio_lower": str(area_lower/formal_upper)
}, indent=2))
