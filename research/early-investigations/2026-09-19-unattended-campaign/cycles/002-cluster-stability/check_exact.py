"""Exact rational checks for cycle 002. No numerical spectral claims."""

from fractions import Fraction as F
import json
from pathlib import Path


def fraction_data(x):
    return {"numerator": x.numerator, "denominator": x.denominator}


L = F(93, 23)
h = F(1, 100)
c_over_pi_lower = F(23, 4)
A_over_pi = F(800, 309)

component_gap = c_over_pi_lower * (1 / (L + h) + 2 / (9 + h)) - A_over_pi
exact_head_gap = c_over_pi_lower * (1 / L + F(2, 9)) - A_over_pi
polya_gap = F(24) - A_over_pi * (9 + h)
cell_count_upper = A_over_pi * (9 + 2 * h) / c_over_pi_lower
cutoff_error_factor = (F(1, 8) + F(1, 4) + F(1, 64)) / F(7, 8)

assert L + h < 9 - h
assert component_gap == F(274868675, 2595607107) > 0
assert exact_head_gap == F(12739, 114948) > 0
assert polya_gap == F(208, 309) > 0
assert cell_count_upper == F(28864, 7107) < 5
assert cutoff_error_factor == F(25, 56) < 1

result = {
    "scope": "Exact rational arithmetic only; no continuum spectrum computed.",
    "component_gap_over_pi": fraction_data(component_gap),
    "exact_head_gap_over_pi": fraction_data(exact_head_gap),
    "polya_gap_over_pi": fraction_data(polya_gap),
    "cell_count_strict_upper_bound": fraction_data(cell_count_upper),
    "cutoff_error_factor": fraction_data(cutoff_error_factor),
    "checks_passed": True,
}
output_path = Path(__file__).with_name("exact_checks.json")
output_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
print(json.dumps(result, indent=2))
