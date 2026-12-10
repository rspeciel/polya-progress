"""Exact arithmetic checks for the displayed constants, not spectral certification.

Run with Python 3 from any directory. Only the standard library is used.
"""

from fractions import Fraction as F
import json


def multiply(a, b):
    """Multiply polynomials represented by ascending rational coefficients."""
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


checks = {
    "rank_coefficient": (27 * F(22, 7) * F(13, 12) ** 3, F(108)),
    "box_side_squared_coefficient": (
        108 * F(22, 7) ** 2 * F(13, 12) ** 3,
        F(1600),
    ),
    "trace_coefficient": (16 * F(22, 7) + 16 * F(9, 5), F(80)),
    "sqrt_pi_bound_squared": (F(22, 7), F(9, 5) ** 2),
    "pattern_exponent_coefficient": (F(41**2 * 2**28 * 12**5), F(2**57)),
}
report = {}
for name, (left, right) in checks.items():
    if not left < right:
        raise ArithmeticError((name, left, right))
    report[name] = {"left": str(left), "relation": "<", "right": str(right)}

overhang = F(2**14) * F(1, 2**13) ** 2 * F(128) ** 2
if overhang != 4:
    raise ArithmeticError("Overhang coefficient")
report["overhang_coefficient"] = str(overhang)

ims = multiply(
    [F(1), F(-1)],
    multiply([F(1), F(1, 6)], multiply([F(1), F(1, 6)], [F(1), F(1, 6)])),
)
if ims != [F(1), F(-1, 2), F(-5, 12), F(-17, 216), F(-1, 216)]:
    raise ArithmeticError("IMS margin polynomial")
report["ims_polynomial_coefficients"] = [str(x) for x in ims]

margin = multiply([F(1), F(-3)], multiply([F(1), F(-1)], [F(1), F(-1)]))
if margin != [F(1), F(-5), F(7), F(-3)]:
    raise ArithmeticError("Final margin polynomial")
report["final_margin_polynomial_coefficients"] = [str(x) for x in margin]
report["scope"] = "Exact rational constant checks only; no eigenvalue computations."
print(json.dumps(report, indent=2))
