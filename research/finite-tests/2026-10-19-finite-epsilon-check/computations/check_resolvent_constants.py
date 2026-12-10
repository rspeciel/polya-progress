"""Exact constants in the scalar-resolvent note; no spectral computation.

Run with Python 3 and its standard library. Prints JSON without writing files.
The analytic comparison and termination proofs remain separate dependencies.
"""
from fractions import Fraction as F
import json


overhang_upper = F(2**16, 3**4)  # pi > 3
assert overhang_upper < 2**10
pattern_coefficient = 41**2 * 2**14 * 12**3
assert pattern_coefficient < 2**36
# ell^2 <= 2^-12 q^3, alpha=q/2; the area allowance is at most q.
area_coefficient = F(2**10 * 4, 2**12)
assert area_coefficient == 1

# (1-3q)(1-q) - (1-6q)(1+q)^2 = 14q^2+6q^3.
def product(*factors):
    out = [F(1)]
    for factor in factors:
        new = [F(0)] * (len(out) + len(factor) - 1)
        for i, a in enumerate(out):
            for j, b in enumerate(factor):
                new[i + j] += a * b
        out = new
    return out


left = product([1, -3], [1, -1]) + [F(0)]
right = product([1, -6], [1, 1], [1, 1])
gap = [a - b for a, b in zip(left, right)]
assert gap == [0, 0, 14, 6]

print(json.dumps({
    "status": "PASS",
    "overhang_coefficient_using_pi_gt_3": str(overhang_upper),
    "overhang_upper_threshold": 2**10,
    "pattern_coefficient": pattern_coefficient,
    "pattern_upper_threshold": 2**36,
    "relative_area_coefficient": str(area_coefficient),
    "final_margin_polynomial_ascending": [str(x) for x in gap],
    "scope": "Exact finite arithmetic only; no resolvent proof audit, eigenvalue enclosure or polygon enumeration."
}, indent=2))
