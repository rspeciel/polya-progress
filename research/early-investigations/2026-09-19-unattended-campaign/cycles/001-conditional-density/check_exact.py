"""Exact finite checks accompanying RESULT.md; not a continuum certificate."""

from fractions import Fraction as F
import json
from math import isqrt
from pathlib import Path


def radial_square(coefficients):
    return sum(
        (a * b / F(i + j + 2)
         for i, a in coefficients.items()
         for j, b in coefficients.items()),
        F(0),
    )


trial = {0: F(1), 2: F(-4, 3), 4: F(1, 3)}
derivative = {k - 1: k * v for k, v in trial.items() if k}
rayleigh = radial_square(derivative) / radial_square(trial)
assert rayleigh == F(110, 19)

records = []
for radius_squared in (2, 8, 18, 32, 50):
    modes = [
        (n, l)
        for n in range(1, isqrt(radius_squared) + 1)
        for l in range(1, isqrt(radius_squared) + 1)
        if n * n + l * l <= radius_squared
    ]
    deficits = {
        p: F(radius_squared - p[0] ** 2 - p[1] ** 2, radius_squared)
        for p in modes
    }
    tau = sum(deficits.values(), F(0))
    rows = {
        n: [p for p in modes if p[0] == n]
        for n in sorted({p[0] for p in modes})
    }
    grouped = len(modes) * tau + sum(
        (len(ps) * sum((deficits[p] for p in ps), F(0))
         for ps in rows.values()), F(0)
    ) + tau / 4
    pairwise = sum(
        (deficits[v]
         * (1 + F(int(u[0] == v[0]), 2))
         * (1 + F(int(u[1] == v[1]), 2))
         for u in modes for v in modes), F(0)
    )
    assert grouped == pairwise
    records.append({
        "R_squared": radius_squared,
        "rank": len(modes),
        "all_modes": [
            {"n": p[0], "l": p[1], "deficit": str(deficits[p])}
            for p in modes
        ],
        "tau": str(tau),
        "unit_square_overlap_grouped": str(grouped),
        "unit_square_overlap_pairwise": str(pairwise),
        "identity_passed": True,
    })

result = {
    "arithmetic": "Python standard-library exact rational arithmetic",
    "scope": "Five finite cosine-overlap checks and one disk trial quotient",
    "limits": "Does not compute Q or D, certify eigenvalue errors, or prove the infinite square asymptotic",
    "disk_trial_rayleigh": str(rayleigh),
    "records": records,
}
output = Path(__file__).with_name("exact_checks.json")
output.write_text(json.dumps(result, indent=2) + "\n")
print(json.dumps({"output": str(output), "five_overlap_checks_passed": True,
                  "disk_trial_rayleigh": str(rayleigh)}))
