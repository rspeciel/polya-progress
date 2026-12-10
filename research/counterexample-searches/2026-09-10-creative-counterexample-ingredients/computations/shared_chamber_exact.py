#!/usr/bin/env python3
"""Exact rank/area diagnostic; this does not compute the full interface inertia.

Run with Python 3. Only the standard library is used. The accompanying note
derives the elementary sine integrals whose rational ratios are checked here.
The JSON output is written beside this script.
"""
from decimal import Decimal, localcontext
from fractions import Fraction as F
import json
from pathlib import Path


def arctan_interval(x, n):
    """Alternating-series enclosure for atan(x), 0 < x < 1."""
    assert 0 < x < 1 and n > 0
    partial = sum(((-1) ** j) * x ** (2 * j + 1) / (2 * j + 1)
                  for j in range(n))
    adjacent = partial + ((-1) ** n) * x ** (2 * n + 1) / (2 * n + 1)
    return min(partial, adjacent), max(partial, adjacent)


def decimal_string(x):
    # Presentation only; the Fraction strings in the JSON carry the proof.
    with localcontext() as context:
        context.prec = 35
        return str(Decimal(x.numerator) / Decimal(x.denominator))


def record_interval(lo, hi):
    assert lo < hi
    return {"lower_exact": str(lo), "upper_exact": str(hi),
            "lower_decimal_display": decimal_string(lo),
            "upper_decimal_display": decimal_string(hi)}


def main():
    # Unit period; strip bottom y=0, top y=H. Chamber bottom is y=H+b.
    H, w, d, a, b = F(1), F(4, 5), F(3, 5), F(1, 10), F(1, 20)
    E_over_pi2 = F(24991, 900)
    area = H + w * d + 2 * a * b
    assert area == F(149, 100)
    assert F(4) ** 2 / w ** 2 + 1 / d ** 2 - E_over_pi2 == F(1, 100)

    # Full separated chamber count, strict at the indicated threshold.
    chamber = []
    p = 1
    while F(p * p) / w ** 2 < E_over_pi2:
        q = 1
        while F(p * p) / w ** 2 + F(q * q) / d ** 2 < E_over_pi2:
            chamber.append({"p": p, "q": q,
                            "lambda_over_pi2": str(F(p * p) / w ** 2 + F(q * q) / d ** 2)})
            q += 1
        p += 1
    chamber.sort(key=lambda row: F(row["lambda_over_pi2"]))
    assert {(row["p"], row["q"]) for row in chamber} == {
        (1, 1), (2, 1), (3, 1), (1, 2), (2, 2), (3, 2), (1, 3)}
    # Both narrow necks have their first separated level above E.
    neck_first = 1 / a ** 2 + 1 / b ** 2
    assert neck_first > E_over_pi2

    # Periodic (Bloch phase zero) base-strip modes exp(2*pi*i*n*x) sin(r*pi*y).
    nmax = 0
    while 4 * (nmax + 1) ** 2 < E_over_pi2:
        nmax += 1
    strip = []
    for n in range(-nmax, nmax + 1):
        r = 1
        while F(4 * n * n) + F(r * r) / H ** 2 < E_over_pi2:
            strip.append({"n": n, "r": r,
                          "lambda_over_pi2": str(F(4 * n * n) + F(r * r) / H ** 2)})
            r += 1
    strip.sort(key=lambda row: (F(row["lambda_over_pi2"]), row["n"], row["r"]))
    assert len(strip) == 19 and len(chamber) == 7
    separated = len(strip) + len(chamber)
    assert separated == 26

    # Rigorous pi enclosure from Machin's identity and alternating series.
    atan5_lo, atan5_hi = arctan_interval(F(1, 5), 40)
    atan239_lo, atan239_hi = arctan_interval(F(1, 239), 12)
    pi_lo = 16 * atan5_lo - 4 * atan239_hi
    pi_hi = 16 * atan5_hi - 4 * atan239_lo
    assert F(3) < pi_lo < pi_hi < F(22, 7)
    budget_factor = area * E_over_pi2 / 4
    assert budget_factor == F(3723659, 360000)
    budget_lo, budget_hi = budget_factor * pi_lo, budget_factor * pi_hi
    assert F(32) < budget_lo < budget_hi < F(33)
    readable_lo, readable_hi = F(324950548857, 10**10), F(324950548858, 10**10)
    assert readable_lo < budget_lo < budget_hi < readable_hi
    needed_inertia = 33 - separated
    assert needed_inertia == 7

    # Ratios of right-mouth r=3/r=1 couplings for even horizontal p=2,6.
    # These arise from 2*beta_r*cos(alpha_p*a/2)/(beta_r^2-alpha_p^2),
    # alpha_p=p*pi/w and beta_r=r*pi/a; all other factors cancel.
    def ratio_31(p):
        alpha2 = F(p * p) / w ** 2
        beta1_2 = 1 / a ** 2
        return 3 * (beta1_2 - alpha2) / (9 * beta1_2 - alpha2)

    ratio2, ratio6 = ratio_31(2), ratio_31(6)
    assert ratio2 == F(45, 143)
    assert ratio6 == F(7, 45)
    gap = ratio6 - ratio2
    assert gap == -F(1024, 6435)
    # Independently scaled coupling rows in the antisymmetric trace basis:
    rows = [[F(1), F(0), ratio2], [F(0), F(1), F(0)], [F(1), F(0), ratio6]]
    determinant = rows[0][0] * (rows[1][1] * rows[2][2] - rows[1][2] * rows[2][1]) + rows[0][2] * (rows[1][0] * rows[2][1] - rows[1][1] * rows[2][0])
    assert determinant == gap != 0
    # A basis of the lower-p=2 annihilator is u=(-ratio2,0,1), v=(0,1,0).
    lower_annihilator = [[-ratio2, F(0), F(1)], [F(0), F(1), F(0)]]
    def dot(x, y):
        return sum(a * b for a, b in zip(x, y))
    assert all(dot(rows[0], vector) == 0 for vector in lower_annihilator)
    restricted = [[dot(row, vector) for vector in lower_annihilator] for row in rows[1:]]
    restricted_determinant = restricted[0][0] * restricted[1][1] - restricted[0][1] * restricted[1][0]
    assert restricted_determinant == F(1024, 6435)

    payload = {
        "status": "Exact arithmetic diagnostic; no full DtN matrix or inertia computed; no counterexample",
        "geometry": {"period": "1", "strip_height": str(H), "chamber_width": str(w),
                     "chamber_depth": str(d), "chamber_center_x": "1/2",
                     "neck_width": str(a), "neck_length": str(b),
                     "neck_centers_x": ["3/10", "7/10"], "area_per_period": str(area)},
        "E_over_pi_squared": str(E_over_pi2),
        "pi_enclosure_method": "pi=16*atan(1/5)-4*atan(1/239), alternating series with 40 and 12 terms",
        "pi_interval": record_interval(pi_lo, pi_hi),
        "separated_chamber_modes": chamber,
        "separated_neck_count": 0,
        "neck_first_lambda_over_pi_squared": str(neck_first),
        "q_zero_separated_strip_modes": strip,
        "q_zero_separated_count": separated,
        "weyl_budget_exact_form": "(3723659/360000)*pi",
        "weyl_budget_interval": record_interval(budget_lo, budget_hi),
        "weyl_budget_readable_interval": record_interval(readable_lo, readable_hi),
        "required_full_interface_negative_inertia_at_q_zero_for_pointwise_surplus": needed_inertia,
        "trace_local_sine_orders": [1, 2, 3],
        "antisymmetric_trace_dimension": 3,
        "lower_chamber_horizontal_index_surviving_antisymmetry": 2,
        "coupling_ratio_p2_r3_over_r1": str(ratio2),
        "coupling_ratio_p6_r3_over_r1": str(ratio6),
        "scaled_rows_g2_g4_g6": [[str(x) for x in row] for row in rows],
        "scaled_row_determinant": str(determinant),
        "lower_annihilator_basis": [[str(x) for x in row] for row in lower_annihilator],
        "higher_rows_on_lower_annihilator": [[str(x) for x in row] for row in restricted],
        "higher_restricted_determinant": str(restricted_determinant),
        "higher_restricted_rank": 2,
        "unperformed": ["full 12 by 12 DtN matrix", "full interface negative inertia",
                        "Bloch phase integration", "bounded-domain boundary loss", "counterexample certification"]
    }
    output = Path(__file__).with_suffix(".json")
    output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print("Verified: area 149/100; 19 strip + 7 chamber + 0 neck modes at q=0.")
    print("Weyl budget strictly between", decimal_string(readable_lo), "and", decimal_string(readable_hi))
    print("Pointwise surplus needs at least 7 full interface negative directions.")
    print("After lower-mode cancellation, two higher orbital coupling rows have exact rank 2.")
    print("No full interface inertia or counterexample is claimed.")


if __name__ == "__main__":
    main()
