"""Exact rational diagnostics for RESULT.md; no spectral or proof certificate."""
from fractions import Fraction as F
import json


def edge(x, y):
    z = x + y
    return (1 - x) * (y - 1) * z / (x * y * (z - 1))


count = 0
for denominator in range(1, 11):
    for numerator in range(1, denominator + 1):
        x = F(numerator, denominator)
        for k in range(11):
            y = 1 + F(k, denominator)
            assert 1 / x + 1 / y == 1 + 1 / (x + y - 1) + edge(x, y)
            assert edge(x, y) >= 0
            count += 1

samples = [(F(1, 5), F(1, 2), F(3)),
           (F(3, 10), F(2, 3), F(2)),
           (F(1, 2), F(1), F(4, 3))]
assert sum(p for p, _, _ in samples) == 1
mean_z = sum(p * (x + y) for p, x, y in samples)
r = mean_z / 4
lhs = sum(p * (1 / x + 1 / y) / 2 for p, x, y in samples)
spread = sum(p * (x + y - mean_z)**2 / (x + y - 1)
             for p, x, y in samples) / (2 * (mean_z - 1)**2)
rhs = 2 * r / (4 * r - 1) + spread + sum(p * edge(x, y) / 2 for p, x, y in samples)
assert lhs == rhs

rows = []
for r in [F(1, 2), F(5, 8), F(3, 4), F(7, 8), F(1)]:
    base = 2 * r / (4 * r - 1)
    budget = (2 * r - 1) / (4 * r - 1)
    assert base + budget == 1
    assert base - 1 / (2 * r) == (2 * r - 1)**2 / (2 * r * (4 * r - 1))
    rows.append({"r": str(r), "base": str(base), "required_budget": str(budget)})

print(json.dumps({"status": "passed exact finite diagnostics",
                  "endpoint_samples": count,
                  "finite_distribution_identity": True,
                  "budget": rows,
                  "proof_certificate": False}, indent=2))
