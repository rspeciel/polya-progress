#!/usr/bin/env python3
"""Exact finite algebra accompanying RESULT.md; no spectral numerics.

The analytic infinite tail, Sobolev identities and domain constructions
are proved in the report. Fractions here check finite coefficients,
cutoff ordering and explicit sufficient bounds, using 3 < pi < 22/7.
"""

from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path
import json


def fs(x):
    x = F(x)
    return str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"


def derivative_coefficient(p, s):
    if (p + s) % 2 == 0:
        return F(0)
    return F(4 * p * s, s * s - p * p)


def compressed_squares(max_n):
    """Coefficient of ell^(-2) in the full ordered compression sum."""
    totals = [F(0)]
    for n in range(1, max_n + 1):
        added = 2 * sum((derivative_coefficient(p, n) ** 2
                         for p in range(1, n)), F(0))
        totals.append(totals[-1] + added)
    return totals


def harmonic(n):
    return sum((F(1, k) for k in range(1, n + 1)), F(0))


def main():
    pi_squared_lower = F(9)
    pi_squared_upper = F(484, 49)
    totals = compressed_squares(64)
    rectangle_cases = []
    for m in [2, 4, 8, 16, 32, 64]:
        h_m = harmonic(m)
        x_coefficient = F(m * (m + 1) * (2 * m + 1), 6)
        i_coefficient = totals[m]
        leakage_upper = pi_squared_upper * x_coefficient - i_coefficient
        analytic_leakage_bound = 32 * m * m * h_m
        assert 0 < i_coefficient < pi_squared_upper * x_coefficient
        assert leakage_upper <= analytic_leakage_bound
        matrix = [[fs(derivative_coefficient(p, s))
                   for s in range(1, m + 1)] for p in range(1, m + 1)]
        assert all(F(matrix[p - 1][s - 1]) == -F(matrix[s - 1][p - 1])
                   for p in range(1, m + 1) for s in range(1, m + 1))
        for a in [F(1, 3), F(1), F(3)]:
            gap = 3 - a + a / (m * m)
            assert gap > 0
            r = (1 + a * F((m + 1) * (2 * m + 1), 6 * m * m)) / (1 + a)
            r_limit = (1 + a / 3) / (1 + a)
            assert r > r_limit
            factor = a / ((1 + a) * m ** 3)
            rectangle_cases.append({
                "m": m, "a": fs(a), "area": 1,
                "gap_divided_by_pi2_m_over_sqrta": fs(gap),
                "r": fs(r), "r_limit": fs(r_limit),
                "I_times_ell_squared": fs(i_coefficient),
                "longitudinal_total_energy_times_ell_squared_over_pi_squared": fs(x_coefficient),
                "leakage_times_ell_squared_upper_using_pi_lt_22_over_7": fs(leakage_upper),
                "proved_leakage_times_ell_squared_upper": fs(analytic_leakage_bound),
                "I_over_mE_lower": fs(factor * i_coefficient / pi_squared_upper),
                "I_over_mE_upper": fs(factor * i_coefficient / pi_squared_lower),
                "D_over_mE_upper_using_pi_gt_3": fs(32 * a * h_m / (9 * (1 + a) * m)),
                "transverse_compression": "zero matrix",
                "curvature": "zero matrix",
                "longitudinal_derivative_matrix_times_ell": matrix if a == 1 and m <= 16 else "determined by equation (9) and m",
            })

    dyadic_cases = []
    for h in [8, 10, 12, 16, 20]:
        epsilon = F(32 * (h + 1), 3 * (2 ** h))
        assert 0 < epsilon < 1
        dyadic_cases.append({"h": h, "m": 2 ** h,
                             "epsilon": fs(epsilon),
                             "proved_D_over_I_upper": fs(epsilon / (1 - epsilon))})
    assert dyadic_cases[3]["proved_D_over_I_upper"] == "17/6127"

    fixed_mean_cases = []
    for r in [F(3, 5), F(2, 3), F(3, 4), F(9, 10)]:
        m = 64
        s = F((m + 1) * (2 * m + 1), 6 * m * m)
        a = (1 - r) / (r - s)
        assert 0 < a <= 3 and (1 + a * s) / (1 + a) == r
        fixed_mean_cases.append({"m": m, "r_exact": fs(r), "a": fs(a)})

    square_cases = []
    for n in [4, 8, 16, 32, 64]:
        radius_squared = n * n + 1
        rows = [isqrt(radius_squared - q * q) for q in range(1, n + 1)]
        modes = [(p, q) for q in range(1, n + 1)
                 for p in range(1, rows[q - 1] + 1)]
        m = len(modes)
        s_coefficient = sum(p * p + q * q for p, q in modes)
        assert max(p * p + q * q for p, q in modes) == radius_squared
        i_coefficient = 2 * sum((totals[k] for k in rows), F(0))
        leakage_upper = pi_squared_upper * s_coefficient - i_coefficient
        analytic_leakage_bound = 64 * n ** 3 * harmonic(n)
        assert 0 < i_coefficient < pi_squared_upper * s_coefficient
        assert leakage_upper <= analytic_leakage_bound
        square_cases.append({
            "N": n, "R_squared": radius_squared, "cutoff_over_pi_squared": radius_squared,
            "row_lengths": rows, "rank": m,
            "S_over_pi_squared": s_coefficient,
            "I": fs(i_coefficient),
            "r": fs(F(s_coefficient, m * radius_squared)),
            "proved_S_minus_I_upper": fs(analytic_leakage_bound),
            "checked_S_minus_I_upper_using_pi_lt_22_over_7": fs(leakage_upper),
            "mixture_beta_1_disk_count": m,
            "mixture_beta_1_rank": 2 * m,
            "mixture_beta_1_r": fs(F(s_coefficient + m * radius_squared,
                                      2 * m * radius_squared)),
        })

    a, b = F(57, 10), F(59, 4)
    profile_numerator_lower = 2*a*a + a*b + 8*b - 8*a - b*b
    j0_lower = sum((F((-1)**k, factorial(k)**2) * F(57, 40)**k
                    for k in range(4)), F(0))
    j1_upper = sum((F((-1)**k, factorial(k)*factorial(k+1)) * F(59, 16)**k
                    for k in range(7)), F(0))
    assert j0_lower == F(583, 256000) > 0
    assert j1_upper == F(-110449898327, 60881161420800) < 0
    assert profile_numerator_lower == F(1557, 400) > 0

    payload = {
        "status": "Exact finite rational checks passed; analytic proofs and evidence limits in RESULT.md.",
        "pi_interval_input": "3 < pi < 22/7; no floating approximation used",
        "rectangle_cases": rectangle_cases,
        "dyadic_cases": dyadic_cases,
        "fixed_mean_cases": fixed_mean_cases,
        "complete_square_cuts": square_cases,
        "disk_rank_three_profile_countertest": {
            "J0_odd_third_lower_at_57_over_40": fs(j0_lower),
            "J1_even_sixth_upper_at_59_over_16": fs(j1_upper),
            "profile_numerator_lower": fs(profile_numerator_lower),
        },
    }
    destination = Path(__file__).with_name("checks.json")
    destination.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"Passed {len(rectangle_cases)} rectangle cases, {len(dyadic_cases)} exact dyadic criteria, "
          f"{len(square_cases)} full square cuts, and the rank-three disk algebra.")


if __name__ == "__main__":
    main()
