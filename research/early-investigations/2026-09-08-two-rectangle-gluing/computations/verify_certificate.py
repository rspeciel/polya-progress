#!/usr/bin/env python3
"""Independent exact check using transverse-mode sums at every integer energy.

Reads the sibling certificate. Writes verification results to standard output.
Uses no producer functions, floating point, or third-party libraries.
"""
import hashlib
import json
from fractions import Fraction
from math import isqrt
from pathlib import Path

path = Path(__file__).with_name("mixed_count_certificate.json")
certificate = json.loads(path.read_text())
pi_lower = Fraction(*certificate["pi_lower"])
assert pi_lower == 16 * (Fraction(1, 5) - Fraction(1, 375)) - Fraction(4, 239)
assert Fraction(157, 50) < pi_lower
join_margin = pi_lower * Fraction(21, 4) / 8 - 2
assert join_margin > 0

rows = certificate["jump_table"]
assert all(rows[i][0] < rows[i + 1][0] for i in range(len(rows) - 1))
assert len(rows) == certificate["number_of_distinct_jumps"]
running = 0
for energy, multiplicity, count, slack in rows:
    assert 1 <= energy <= certificate["limit_e"] and multiplicity > 0
    running += multiplicity
    assert count == running
    assert slack == pi_lower.numerator * energy - 8 * pi_lower.denominator * count
assert running == certificate["total_mixed_modes"]

cursor = 0
running = 0
failures = []
for energy in range(certificate["limit_e"] + 1):
    # At fixed q, count positive odd integers up to the allowed longitudinal bound.
    direct = sum(
        (isqrt((energy - q * q) // 4) + 1) // 2
        for q in range(1, isqrt(energy) + 1)
    )
    direct += sum(
        (isqrt(energy - 4 * q * q) + 1) // 2
        for q in range(1, isqrt(energy // 4) + 1)
    )
    if cursor < len(rows) and rows[cursor][0] == energy:
        running = rows[cursor][2]
        cursor += 1
    assert direct == running, (energy, direct, running)
    if energy >= 8:
        assert 8 * pi_lower.denominator * direct <= pi_lower.numerator * energy
    elif direct and 8 * pi_lower.denominator * direct > pi_lower.numerator * energy:
        failures.append([energy, direct])

assert cursor == len(rows)
assert failures == [[5, 2]]
print(json.dumps({
    "status": "passed",
    "evidence": "independent exact integer and Fraction arithmetic",
    "certificate_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
    "integer_energies_checked": certificate["limit_e"] + 1,
    "jump_rows_checked": len(rows),
    "total_mixed_modes": running,
    "last_jump": rows[-1][0],
    "join_margin": [join_margin.numerator, join_margin.denominator],
    "integer_energy_mixed_failures": failures,
    "analytic_patch_required": "5 <= e < 21/4; see RESULT.md Section 5",
    "scope": "Finite energy only. Real energies between jumps use constant counts and an increasing area term."
}, indent=2))
