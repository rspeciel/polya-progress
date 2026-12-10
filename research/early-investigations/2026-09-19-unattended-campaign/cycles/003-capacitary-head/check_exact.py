"""Exact arithmetic receipts for cycle 003; no spectral numerics."""

from fractions import Fraction as F
from pathlib import Path
import json


def pack(value):
    return {"numerator": value.numerator, "denominator": value.denominator}


area_cap_over_pi = F(800, 309)
ground = F(93, 23)
threshold = F(9)
bessel_square_lower = F(23, 4)  # Inherited audited strict lower bound.
restricted_area_margin = bessel_square_lower * (1 / ground + 2 / threshold) - area_cap_over_pi
relaxed_product_margin = F(24) - area_cap_over_pi * threshold
transferred_product_margin = F(24) - (area_cap_over_pi + F(1, 100)) * (threshold + F(1, 100))

assert restricted_area_margin == F(12739, 114948) > 0
assert relaxed_product_margin == F(72, 103) > 0
assert transferred_product_margin == F(1801591, 3090000) > 0

result = {
    "scope": "Rational margins only; inherited Bessel bound not re-proved, no eigenvalues computed.",
    "restricted_area_margin_over_pi": pack(restricted_area_margin),
    "relaxed_product_margin_over_pi": pack(relaxed_product_margin),
    "transferred_product_margin_over_pi": pack(transferred_product_margin),
    "checks_passed": True,
}
Path(__file__).with_name("exact_checks.json").write_text(json.dumps(result, indent=2) + "\n")
print(json.dumps(result, indent=2))
