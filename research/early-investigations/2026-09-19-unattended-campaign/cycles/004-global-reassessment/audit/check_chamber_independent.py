#!/usr/bin/env python3
"""Independent rational recomputation for the chamber-window audit.

Standard library only. Writes its evidence beside this script. Does not change
the audited constructor/coordinator files or use a numerical eigensolver.
"""
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json


def main():
    audit = Path(__file__).resolve().parent
    base = audit.parent
    checks = {"sha256": {
        p: hashlib.sha256((base / p).read_bytes()).hexdigest()
        for p in ["CHAMBER_BRACKET.md", "check_chamber_bracket.py",
                  "chamber_bracket_exact.json"]
    }}

    # Use the odd vertical numerator s=2q+1 instead of the source's q formula.
    accepted = []
    alllevels = []
    for p in range(1, 11):
        for s in range(1, 22, 2):
            value = Q(225 * p * p + 100 * s * s, 144)
            alllevels.append((value, p, (s - 1) // 2))
            if value <= 29:
                accepted.append((value, p, (s - 1) // 2))
    accepted.sort()
    assert len(accepted) == 9 and accepted[-1][0] < 27
    assert min(z for z, p, q in alllevels if z > 29) == Q(125, 4)
    # Beyond the finite enumeration each positive separated contribution
    # already exceeds 29, so no omitted level lies in the window.
    assert Q(25 * 11**2, 16) > 29 and Q(25 * 23**2, 36) > 29
    checks["all_chamber_levels_through_29"] = [
        dict(value=str(z), p=p, q=q) for z, p, q in accepted
    ]
    old = json.loads((base / "chamber_bracket_exact.json").read_text())
    assert [(str(z), p, q) for z, p, q in accepted] == [
        (d["energy_over_pi_squared"], d["p"], d["q"])
        for d in old["chamber_DN_modes"]
    ]

    ceilings = [Q(52, 10), Q(50, 10), Q(46, 10), Q(39, 10), Q(26, 10)]
    radicands = [Q(108 - (2 * r + 1)**2, 4) for r in range(5)]
    gaps = [b * b - a for a, b in zip(radicands, ceilings)]
    assert all(d > 0 for d in gaps)
    margin = Q(149, 400) * Q(31, 10) * 27 - (9 + sum(ceilings))
    assert margin == Q(3513, 4000)
    pi_lo = 16 * Q(74, 375) - 4 * Q(1, 239)
    assert pi_lo > Q(31, 10)
    assert min(radicands) > Q(25, 4)
    assert Q(149, 400) * 3 - 1 == Q(47, 400) > 0
    checks.update(
        radical_gaps=list(map(str, gaps)),
        certified_pi_lower=str(pi_lo),
        pi_lower_over_31_10=str(pi_lo - Q(31, 10)),
        uniform_margin=str(margin),
        comparison_derivative_gap_lower="47/400",
        area_per_cell=str(Q(1) + Q(4, 5) * Q(3, 5) + 2 * Q(1, 10) * Q(1, 20)),
    )

    # Additional check of the retained phase-zero comparison count. The
    # written theorem uses finite Dirichlet-ended chains, not this diagnostic.
    energy = Q(24991, 900)
    count = sum(
        4 * h * h + Q(s * s, 4) <= energy
        for h in range(-20, 21) for s in range(1, 42, 2)
    )
    assert count == 21
    assert 4 * 21**2 > energy and Q(43**2, 4) > energy
    checks["target_zero_phase_comparison_count"] = count + len(accepted)
    checks["status"] = (
        "Independent exact arithmetic passed; written analytic audit recorded separately."
    )
    (audit / "chamber_independent_exact.json").write_text(
        json.dumps(checks, indent=2) + "\n"
    )
    print("Independent chamber enumeration, radical margins, pi lower bound, and uniform margin passed.")


if __name__ == "__main__":
    main()
