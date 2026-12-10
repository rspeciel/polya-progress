"""Finite rational checks supporting the written Bessel separation proof."""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import json

partial = sum(((-1) ** n * F(3, 2) ** n / factorial(n) ** 2 for n in range(5)), F(0))
assert partial == -F(23, 1024)
# Ascending coefficient order.
p = [F(1), -F(1, 2), F(1, 12), -F(1, 144)]
derivative = [(n + 1) * p[n + 1] for n in range(3)]
assert derivative == [-F(1, 2), F(1, 6), -F(1, 48)]
assert derivative == [-F(24, 48), F(8, 48), -F(1, 48)]
endpoint = sum((coefficient * 3 ** n for n, coefficient in enumerate(p)), F(0))
assert endpoint == F(1, 16)
result = {
    "status": "passed",
    "J0_even_partial_sum_at_squared_argument_6": str(partial),
    "J1_lower_polynomial_at_t_3": str(endpoint),
    "derivative_identity": "p'(t) = -((t-4)^2+8)/48",
    "scope": "Exact rational identities only; infinite series and spectral conclusions use the written proof."
}
Path(__file__).with_name("checks.json").write_text(json.dumps(result, indent=2) + "\n")
print(json.dumps(result, indent=2))
