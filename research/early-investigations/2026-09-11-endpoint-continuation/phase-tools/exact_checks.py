#!/usr/bin/env python3
"""Check exact arithmetic in REPORT.md; not an analytic or Lean certificate."""
from fractions import Fraction as Q
import json
from pathlib import Path


def moment(k):
    # Integral_0^3 x^k (3-x)/4 dx.
    return (Q(3 * 3**(k + 1), k + 1) - Q(3**(k + 2), k + 2)) / 4


raw = [moment(k) for k in range(3)]
assert raw == [Q(9, 8), Q(9, 8), Q(27, 16)]
normalized = [Q(8, 9) * x for x in raw]
assert normalized == [1, 1, Q(3, 2)]
variance = normalized[2] - 2 * normalized[1] + normalized[0]
assert variance == Q(1, 2)
assert 15**2 * Q(8, 9) == 200  # sup norm squared coefficient before 1/pi
assert Q(200) * variance == 100  # residual norm squared coefficient before 1/pi
n_to_two_thirds = 10000  # n=10^6
defect_coefficient_before_inverse_pi = Q(100, n_to_two_thirds)
capture_at_formal_area = Q(200) * Q(32, 9) / n_to_two_thirds
assert defect_coefficient_before_inverse_pi == Q(1, 100)
assert capture_at_formal_area == Q(16, 225)
result = {
    "status": "PASS",
    "scope": "Exact rational arithmetic only; analytic proofs are in REPORT.md",
    "raw_energy_variable_moments": list(map(str, raw)),
    "normalized_moments": list(map(str, normalized)),
    "residual_variance": str(variance),
    "n_1e6_defect_bound_coefficient_before_inverse_pi": str(defect_coefficient_before_inverse_pi),
    "n_1e6_capture_bound_at_area_32pi_over9": str(capture_at_formal_area),
}
Path(__file__).with_name('exact_checks.json').write_text(json.dumps(result, indent=2) + '\n')
print(json.dumps(result, indent=2))
