"""Arithmetic check of the explicit pair; no eigenvalue approximation."""

from fractions import Fraction
import json
import math
from pathlib import Path


def pair(n):
    m = 128 * (n - 1)
    p, q = m + 1, n - 2
    lower_over_pi2 = Fraction(m * m, 64) + n * n
    upper_over_pi2 = Fraction(p * p, 64) + q * q
    gap_over_pi2 = upper_over_pi2 - lower_over_pi2
    assert gap_over_pi2 == Fraction(1, 64)
    coupling = Fraction(
        n * (n - 2) * (2 * m * m + 2 * m + 1),
        4 * (n - 1) * (2 * m + 1),
    )
    mean_over_pi2 = (lower_over_pi2 + upper_over_pi2) / 2
    return {
        "n": n,
        "m": m,
        "p": p,
        "q": q,
        "gap_over_pi_squared": str(gap_over_pi2),
        "coupling_exact": str(coupling),
        "mean_energy_over_pi_squared_exact": str(mean_over_pi2),
        "coupling_over_mean_energy": float(coupling / mean_over_pi2)
        / math.pi**2,
    }


result = {
    "purpose": "Exact arithmetic check of a two-mode form compression",
    "cases": [pair(n) for n in (3, 10, 100, 1000)],
    "predicted_limit": 32 / (257 * math.pi**2),
    "not_a_continuum_spectral_certificate": True,
}
target = Path(__file__).with_suffix(".json")
target.write_text(json.dumps(result, indent=2) + "\n")
print(target)
