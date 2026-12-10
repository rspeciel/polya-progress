"""Exact finite algebra checks plus separately labelled rectangle diagnostics.

Uses only Python's standard library. No numerical item is a continuum proof
certificate. The analytic all-domain argument is in RESULT.md/RIGIDITY.md.
"""

from fractions import Fraction as F
from math import sin, cos, pi, sqrt
import json


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def edge(x, y):
    z = x + y
    return (1 - x) * (y - 1) * z / (x * y * (z - 1))


def exact_checks():
    skew_checks = 0
    pairing_checks = 0
    for n in range(1, 9):
        for seed in range(1, 13):
            u = [F((seed * (j + 1)) % 11 - 5, j + 2) for j in range(n)]
            rho = dot(u, u)
            total_left = F(0)
            total_right = F(0)
            for ell in range(2):
                a = [[F((i + 1) * (j + 2) + seed + ell, i + j + 2)
                      if i < j else F(0) for j in range(n)] for i in range(n)]
                for i in range(n):
                    for j in range(i):
                        a[i][j] = -a[j][i]
                au = [dot(row, u) for row in a]
                derivative = [F((seed + ell + j * j) % 13 - 6, j + 1)
                              for j in range(n)]
                residual = [d - b for d, b in zip(derivative, au)]
                assert dot(u, au) == 0
                assert dot(u, derivative) == dot(u, residual)
                weight = F(ell + 1, seed + 1)
                denom = rho + F(1, seed * seed)
                total_left += weight * dot(u, derivative) ** 2 / denom
                total_right += weight * dot(residual, residual)
            assert total_left <= total_right
            skew_checks += 1

            lam = [F(j * j + seed, 3) for j in range(n)]
            # Arbitrary real symmetric squared coordinate coefficients:
            c2 = [[F((i + j + seed) ** 2, i + j + 2)
                   for j in range(n)] for i in range(n)]
            internal = sum(lam[b] * (lam[a] - lam[b]) * c2[a][b]
                           for a in range(n) for b in range(n))
            squares = sum((lam[a] - lam[b]) ** 2 * c2[a][b]
                          for a in range(n) for b in range(n))
            assert internal == -squares / 2
            pairing_checks += 1

    r, i, g, d, delta = F(3, 4), F(6, 25), F(3, 10), F(9, 20), F(1, 4)
    law = [(F(1, 2), F(99, 100), F(2)),
           (F(1, 2), F(99, 100), F(101, 50))]
    tail = F(1, 100)
    mu = sum(p * x for p, x, y in law)
    nu = sum(p * y for p, x, y in law)
    assert mu == r + i and nu == 3 * r - i
    assert i < g and i < delta and d == r - g
    t = tail + sum(p * (1 / x + 1 / y) / 2 for p, x, y in law)
    bedge = sum(p * edge(x, y) / 2 for p, x, y in law)
    bspread = sum(p * (x + y - 4 * r) ** 2 / (x + y - 1)
                  for p, x, y in law) / (2 * (4 * r - 1) ** 2)
    assert t == 2 * r / (4 * r - 1) + tail + bedge + bspread
    assert tail > 0 and bedge > 0 and bspread > 0 and t < 1
    assert (g + delta) ** 2 < 2 * delta  # stronger than required, since e>1
    assert d > 2 / (10 * t)  # stronger than FK, since gamma<2
    k = r - i
    jensen = 2 * r / (4 * r * r - k * k)
    assert t >= tail + jensen
    return {
        "regularized_skew_Cauchy_examples": skew_checks,
        "internal_weighted_pairing_examples": pairing_checks,
        "strict_constraint_test": {
            "t_exact": str(t),
            "t_decimal_diagnostic": float(t),
            "B_tail": str(tail), "B_edge": str(bedge), "B_spread": str(bspread),
            "J_minus_I_normalized": str(g - i),
            "all_stated_inequalities_hold": True,
            "geometric_realizability_claimed": False,
        },
    }


def derivative_coeff(p, s, length):
    if (p + s) % 2 == 0:
        return F(0)
    return F(4 * p * s, s * s - p * p) / length


def rectangle(a, b, rank, nodes):
    candidates = sorted((F(p * p) / (a * a) + F(q * q) / (b * b), p, q)
                        for p in range(1, 41) for q in range(1, 41))
    modes = candidates[:rank]
    # This guarantees no missed mode can lie below the selected cutoff.
    e0 = modes[-1][0]
    assert F(41 * 41) / (a * a) + 1 / (b * b) > e0
    assert 1 / (a * a) + F(41 * 41) / (b * b) > e0
    s0 = sum(l for l, p, q in modes)
    compressed = F(0)
    for l, p, q in modes:
        for ll, pp, qq in modes:
            if q == qq:
                compressed += derivative_coeff(p, pp, a) ** 2
            if p == pp:
                compressed += derivative_coeff(q, qq, b) ** 2
    energy = pi * pi * float(e0)
    total = pi * pi * float(s0)
    norm = 2 / sqrt(float(a * b))
    density_energy = 0.0
    for ix in range(nodes):
        x = (ix + 0.5) / nodes
        for iy in range(nodes):
            y = (iy + 0.5) / nodes
            rho = 0.0
            rx = 0.0
            ry = 0.0
            for l, p, q in modes:
                sx, sy = sin(pi * p * x), sin(pi * q * y)
                value = norm * sx * sy
                dx = norm * pi * p / float(a) * cos(pi * p * x) * sy
                dy = norm * pi * q / float(b) * sx * cos(pi * q * y)
                rho += value * value
                rx += value * dx
                ry += value * dy
            density_energy += (rx * rx + ry * ry) / rho
    density_energy *= float(a * b) / (nodes * nodes)
    r = float(s0 / (rank * e0))
    t = float(a * b) * energy / (4 * pi * rank)
    i = float(compressed) / (rank * energy)
    lam1 = pi * pi * float(candidates[0][0])
    ly_correction_bound = (pi * rank * rank / float(a * b)
                          + sqrt((pi * rank * rank / float(a * b)) ** 2
                                 + (rank * lam1 / 2) ** 2))
    # Independently sum a finite part of the positive crossing current.
    selected = {(p, q) for l, p, q in modes}
    cross_mass = 0.0
    cross_lower = 0.0
    cutoff = 240
    for l, p, q in modes:
        for s in range(1, cutoff + 1):
            if (s, q) not in selected and s > p and (s + p) % 2:
                w = 64 * p * p * s * s / (pi * pi * (s * s - p * p) ** 3)
                cross_mass += w
                cross_lower += float(l / e0) * w
            if (p, s) not in selected and s > q and (s + q) % 2:
                w = 64 * q * q * s * s / (pi * pi * (s * s - q * q) ** 3)
                cross_mass += w
                cross_lower += float(l / e0) * w
    return {
        "side_lengths": [str(a), str(b)], "rank": rank,
        "selected_modes": [[p, q] for l, p, q in modes],
        "partial_threshold_tie": candidates[rank - 1][0] == candidates[rank][0],
        "r_exact": str(s0 / (rank * e0)), "t_diagnostic": t,
        "I_exact": str(compressed), "I_normalized_diagnostic": i,
        "q_phi_midpoint_diagnostic": density_energy,
        "J_minus_I_diagnostic": total - density_energy - float(compressed),
        "sum_bound_margin_diagnostic": total - ly_correction_bound,
        "cross_mass_truncation_deficit": 1 - cross_mass / (2 * rank),
        "cross_lower_identity_truncation_deficit": r + i - cross_lower / (2 * rank),
        "quadrature_nodes_per_axis": nodes, "crossing_mode_cutoff": cutoff,
        "certified_quadrature_or_tail_error": False,
    }


if __name__ == "__main__":
    cases = [(F(1), F(1), 1), (F(1), F(1), 2), (F(1), F(1), 6),
             (F(3), F(1), 5), (F(2), F(1), 10)]
    output = {
        "status": "passed exact finite checks; continuum proof is in the reports",
        "exact_finite_checks": exact_checks(),
        "rectangle_diagnostics": [rectangle(a, b, m, 80) for a, b, m in cases],
        "proof_of_Polya_claimed": False,
    }
    print(json.dumps(output, indent=2))
