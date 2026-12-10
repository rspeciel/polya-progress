"""Exact finite constants in the round-hole note; no spectral certification.

Uses rational Taylor bounds and polynomial identities. Prints JSON only.
The analytic torsion, radial inequality, packing and spectral proofs remain
separate dependencies.
"""
from fractions import Fraction as F
from math import factorial
import json


def atan_bounds(x, terms):
    partial = sum(((-1)**j * x**(2*j+1) / (2*j+1)
                   for j in range(terms)), F(0))
    next_partial = partial + (-1)**terms * x**(2*terms+1)/(2*terms+1)
    return min(partial, next_partial), max(partial, next_partial)


def product(*factors):
    out = [F(1)]
    for factor in factors:
        new = [F(0)] * (len(out) + len(factor) - 1)
        for i, a in enumerate(out):
            for j, b in enumerate(factor):
                new[i+j] += a*b
        out = new
    return out


a, b = atan_bounds(F(1, 5), 14), atan_bounds(F(1, 239), 14)
pi_lo, pi_hi = 16*a[0]-4*b[1], 16*a[1]-4*b[0]
assert 3 < pi_lo < pi_hi < F(3927, 1250)
x = F(233, 200)
# Alternating terms decrease for these arguments. Even truncations are lower;
# odd truncations are upper. The positive root tan(kappa)=2*kappa lies above x
# when 2*x*cos(x)-sin(x)>0, using the written uniqueness argument.
cos_lo = sum(((-1)**j*x**(2*j)/factorial(2*j) for j in range(14)), F(0))
sin_hi = sum(((-1)**j*x**(2*j+1)/factorial(2*j+1) for j in range(15)), F(0))
root_slack = 2*x*cos_lo-sin_hi
assert root_slack > 0
sqrt3_lo = F(433, 250)
assert sqrt3_lo**2 < 3
family_upper = 50000*F(3927, 1250)**2/(sqrt3_lo*x*x)
assert family_upper < 209929 < 210000
rank_upper = F(125, 8)*pi_hi
assert rank_upper < 50

denominator = product([1, 2], [1, -1], [1, -1], [1, -1], [1, -1])
main = product([1, -3], [1, 1]) + [F(0)]*3
gap = [a-b for a, b in zip(denominator, main)]
assert gap == [0, 0, 1, 8, -7, 2]
auxiliary = product([1, 2], [1, -1], [1, -1])
assert auxiliary == [1, 0, -3, 2]
assert 8-7*F(1, 8) > 0 and 1-pi_hi/8 > F(1, 2)

print(json.dumps({
    "status": "PASS",
    "pi_enclosure": [str(pi_lo), str(pi_hi)],
    "kappa_lower": str(x),
    "two_x_cos_minus_sin_lower": str(root_slack),
    "sqrt3_lower": str(sqrt3_lo),
    "family_constant_upper": str(family_upper),
    "family_rounded_upper": 210000,
    "rank_constant_upper": str(rank_upper),
    "rank_rounded_upper": 50,
    "detection_numerator_ascending": [str(v) for v in gap],
    "auxiliary_product_ascending": [str(v) for v in auxiliary],
    "scope": "Exact Taylor/constant/polynomial checks only; no verification of the analytic reduction, finite spectral enumeration or improved universal coefficient."
}, indent=2))
