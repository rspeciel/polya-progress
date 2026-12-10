#!/usr/bin/env python3
"""Exact finite supplement to d_D(t) < 3t/4.

Only the interval 0 < t <= 100/9 is certified here. The global result
also imports d_D(t) <= 33t/50 + 1 from the existing eccentric-annulus
disk-envelope proof and its 19 October verification. This script does
not regenerate or independently certify that imported envelope.

Run with Python 3, without -O. The JSON is written beside this script.
All mathematical acceptance tests use fractions.Fraction, never floats.
"""

from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path


def text(x):
    return str(x)


def radial_matrices(m, n=5):
    """Basis r^(m+2i)(1-r^2), i=0,...,n-1; angular factor omitted."""
    mass, stiffness = [], []
    for i in range(n):
        mr, kr = [], []
        for j in range(n):
            a = m + i + j
            mr.append(Q(1, (a + 1) * (a + 2) * (a + 3)))
            p, q = m + 2 * i, m + 2 * j
            entry = Q(p * q + m * m, p + q) if p + q else Q(0)
            entry -= Q(p * (q + 2) + m * m, p + q + 2)
            entry -= Q((p + 2) * q + m * m, p + q + 2)
            entry += Q((p + 2) * (q + 2) + m * m, p + q + 4)
            kr.append(entry)
        mass.append(mr)
        stiffness.append(kr)
    return mass, stiffness


def inertia_by_congruence(matrix):
    """Exact symmetric elimination. A nonzero diagonal is always found here.

    Each step is a symmetric permutation followed by a Schur complement;
    Sylvester's law of inertia counts signs of the nonzero scalar pivots.
    No numerical zero decisions or floating-point eigensolvers occur.
    """
    a = [row[:] for row in matrix]
    n = len(a)
    permutation = list(range(n))
    pivots, swaps = [], []
    for j in range(n):
        if a[j][j] == 0:
            u = next((u for u in range(j + 1, n) if a[u][u] != 0), None)
            if u is None:
                raise ArithmeticError("A two-by-two pivot would be needed")
            a[j], a[u] = a[u], a[j]
            for row in a:
                row[j], row[u] = row[u], row[j]
            permutation[j], permutation[u] = permutation[u], permutation[j]
            swaps.append([j, u])
        pivot = a[j][j]
        assert pivot != 0
        pivots.append(pivot)
        for u in range(j + 1, n):
            for v in range(u, n):
                a[u][v] -= a[u][j] * a[v][j] / pivot
                a[v][u] = a[u][v]
    return {
        "negative": sum(p < 0 for p in pivots),
        "positive": sum(p > 0 for p in pivots),
        "pivots": [text(p) for p in pivots],
        "symmetric_swaps": swaps,
        "final_permutation": permutation,
    }


def main():
    cuts = list(map(Q, ["3", "4", "21/4", "31/5", "33/5", "73/10",
                       "8", "171/20", "91/10", "197/20", "103/10"]))
    expected = [1, 3, 5, 6, 8, 10, 12, 14, 17, 19, 23]
    sigma, envelope_slope, envelope_constant = Q(3, 4), Q(33, 50), Q(1)
    tail_start = envelope_constant / (sigma - envelope_slope)
    assert tail_start == Q(100, 9)
    assert cuts == sorted(cuts) and len(set(cuts)) == len(cuts)
    assert cuts[0] == 4 * sigma and cuts[-1] < tail_start

    matrices = [radial_matrices(m) for m in range(7)]
    matrix_records = []
    for m, (mass, stiffness) in enumerate(matrices):
        mass_inertia = inertia_by_congruence(mass)
        assert mass_inertia["positive"] == 5
        matrix_records.append({
            "angular_order": m,
            "mass": [[text(x) for x in row] for row in mass],
            "stiffness": [[text(x) for x in row] for row in stiffness],
            "positive_mass_check": mass_inertia,
        })

    rows = []
    for i, (t, desired) in enumerate(zip(cuts, expected)):
        angular = []
        for m, (mass, stiffness) in enumerate(matrices):
            shifted = [[stiffness[u][v] - t * t * mass[u][v]
                        for v in range(5)] for u in range(5)]
            receipt = inertia_by_congruence(shifted)
            angular.append({"order": m, "multiplicity": 1 if m == 0 else 2,
                            **receipt})
        count = sum(item["multiplicity"] * item["negative"] for item in angular)
        assert count == desired
        right = cuts[i + 1] if i + 1 < len(cuts) else tail_start
        slack = sigma * right - right * right / 4 + count
        assert slack >= 0
        rows.append({
            "frequency": text(t),
            "certified_count_strictly_below_frequency_squared": count,
            "angular_inertias": angular,
            "following_interval_right_endpoint": text(right),
            "right_endpoint_scalar_slack": text(slack),
        })

    assert rows[-1]["right_endpoint_scalar_slack"] == "38/81"
    root = Path(__file__).resolve().parents[4]
    source = root / "research/eccentric-annuli/2026-10-18-eccentric-proof-simplification/eccentric_annuli_simplified.tex"
    specification = root / "research/eccentric-annuli/2026-10-18-eccentric-proof-simplification/verification/proof_finite_certificates.tex"
    output = {
        "status": "PASS: new exact finite supplement only",
        "global_claim": "d_D(t) < 3*t/4 for every t > 0, using the imported envelope",
        "freshly_certified_range": "0 < t <= 100/9",
        "imported_unbounded_input": "d_D(t) <= (33/50)*t + 1 for t >= 0",
        "imported_input_regenerated_here": False,
        "dependency_status": "Recorded verified input; not a fresh independent audit of its native arithmetic or full data",
        "source": {str(source.relative_to(root)): sha256(source.read_bytes()).hexdigest(),
                   str(specification.relative_to(root)): sha256(specification.read_bytes()).hexdigest()},
        "prior_audit": "research/eccentric-annuli/2026-10-19-eccentric-verification/disk-compact/AUDIT.md",
        "arithmetic": "Exact rational symmetric congruence, including pivot permutations",
        "basis": "r^(m+2i)*(1-r^2), i=0,...,4, m=0,...,6, with real angular multiplicities 1,2,...,2",
        "matrices": matrix_records,
        "cutoff_certificates": rows,
        "tail_comparison": {"slope_gap": text(sigma - envelope_slope),
                            "threshold": text(tail_start)},
    }
    destination = Path(__file__).with_suffix(".json")
    destination.write_text(json.dumps(output, indent=2) + "\n")
    print("PASS: 77 exact shifted-matrix inertias, 7 positive mass matrices, 11 interval comparisons.")
    print("Global 3/4 disk bound still imports the previously verified unbounded envelope.")


if __name__ == "__main__":
    main()
