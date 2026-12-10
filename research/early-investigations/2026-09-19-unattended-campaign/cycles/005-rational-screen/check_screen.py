#!/usr/bin/env python3
"""Exact prescribed finite screen; never a solver for the original domain.

Only the Python standard library is used. Run from any working directory.
The output is deterministic and is written beside this script. The loop stops
at the first case whose three inclusive upper counts all exceed the budget.
"""

from fractions import Fraction as F
from itertools import product
import csv
import json
from pathlib import Path


PARAMETERS = {
    "L": [4, 8],
    "w": [F(3, 5), F(4, 5)],
    "d": [F(3, 10), F(2, 5), F(3, 5), F(4, 5)],
    "a": [F(1, 10), F(1, 5)],
    "b": [F(1, 20), F(1, 10)],
    "e": [20, 27, 30, 40, 60],
}


def atan_interval(x, n):
    """For positive x<1 and positive even n, S_n<atan(x)<S_(n+1)."""
    assert 0 < x < 1 and n > 0 and n % 2 == 0
    lower = sum(((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(n)), F(0))
    return lower, lower + x**(2*n+1)/F(2*n+1)


def pi_interval():
    alo, ahi = atan_interval(F(1, 5), 12)
    blo, bhi = atan_interval(F(1, 239), 4)
    lower, upper = 16*alo - 4*bhi, 16*ahi - 4*blo
    assert F(3) < lower < upper < F(22, 7)
    assert upper - lower < F(1, 10**16)
    return lower, upper


def full_modes(width, height, vertical, e):
    """Horizontal DD; vertical DN (either orientation) or NN.

    The tail receipts include the first p above e in every admitted row and
    the first q whose p=1 level exceeds e. Monotonicity exhausts the tail.
    """
    assert width > 0 and height > 0 and vertical in ("DN", "NN")

    def level(p, q):
        v = F(2*q+1, 2) if vertical == "DN" else F(q)
        return F(p*p)/(width*width) + v*v/(height*height)

    strict, equality, rows = [], [], []
    q = 0
    while level(1, q) <= e:
        p = 1
        while level(p, q) <= e:
            value = level(p, q)
            mode = {"p": p, "q": q, "lambda_over_pi_squared": str(value)}
            (strict if value < e else equality).append(mode)
            p += 1
        rows.append({"q": q, "inclusive_count": p-1,
                     "first_omitted_p": p,
                     "first_omitted_level": str(level(p, q))})
        assert level(p, q) > e
        q += 1
    assert level(1, q) > e
    return {
        "width": str(width), "height": str(height),
        "horizontal_bc": "DD", "vertical_bc": vertical,
        "strict_modes": strict, "equality_modes": equality,
        "strict_count": len(strict), "inclusive_count": len(strict)+len(equality),
        "rows": rows,
        "vertical_tail": {"first_omitted_q": q,
                          "p_1_level": str(level(1, q))},
    }


def case_data(index, L, w, d, a, b, e, pi_lo, pi_hi):
    assert 2*a < w < 1 and min(w, d, a, b) > 0
    chamber = [F(1, 2)-w/2, F(1, 2)+w/2]
    necks = [[F(1, 2)+sign*w/4-a/2, F(1, 2)+sign*w/4+a/2]
             for sign in (-1, 1)]
    assert 0 < chamber[0] < necks[0][0] < necks[0][1] < necks[1][0]
    assert necks[1][0] < necks[1][1] < chamber[1] < 1
    A = L*(1+w*d+2*a*b)
    coefficient = A*e/4
    lo, hi = coefficient*pi_lo, coefficient*pi_hi
    floor_lo, floor_hi = lo.numerator//lo.denominator, hi.numerator//hi.denominator
    assert floor_lo == floor_hi, "pi interval fails to determine rank"
    rank = floor_lo + 1
    assert rank-1 < lo < hi < rank
    blocks = {
        "strip": full_modes(F(L), F(1), "DN", e),
        "chamber": full_modes(w, d, "DN", e),
        "neck": full_modes(a, b, "NN", e),
        "filled_strip": full_modes(F(L), 1+b, "DN", e),
        "filled_chamber": full_modes(w, d+b, "DN", e),
    }
    decompositions = {
        "original_cuts": {"strip": 1, "chamber": L, "neck": 2*L},
        "fill_whole_neck_layer": {"filled_strip": 1, "chamber": L},
        "fill_beneath_chambers": {"strip": 1, "filled_chamber": L},
    }
    counts = {}
    for name, pieces in decompositions.items():
        strict = sum(mult*blocks[piece]["strict_count"] for piece, mult in pieces.items())
        inclusive = sum(mult*blocks[piece]["inclusive_count"] for piece, mult in pieces.items())
        counts[name] = {"pieces_with_multiplicities": pieces,
                        "strict": strict, "inclusive": inclusive,
                        "threshold_equalities_with_multiplicity": inclusive-strict,
                        "excludes_inclusive_surplus": inclusive < rank,
                        "excludes_strict_surplus": strict < rank}
        assert (inclusive < rank) == (inclusive < lo)
        assert (inclusive >= rank) == (inclusive > hi)
    survivor = all(not row["excludes_inclusive_surplus"] for row in counts.values())
    return {
        "ordinal": index,
        "parameters": {"L": L, "w": str(w), "d": str(d), "a": str(a),
                       "b": str(b), "e": e},
        "geometry_in_cell_0": {
            "chamber_x": [str(x) for x in chamber],
            "chamber_y": [str(1+b), str(1+b+d)],
            "neck_x": [[str(x) for x in neck] for neck in necks],
            "neck_y": ["1", str(1+b)],
            "translation_indices": list(range(L)),
            "base_strip": [["0", str(L)], ["0", "1"]],
        },
        "original_area": str(A), "budget_coefficient_of_pi": str(coefficient),
        "budget_rational_interval": [str(lo), str(hi)],
        "target_rank": rank, "blocks": blocks, "upper_counts": counts,
        "survives_all_three_inclusive_comparisons": survivor,
    }


def main():
    pi_lo, pi_hi = pi_interval()
    cases = []
    possible_count = 1
    for choices in PARAMETERS.values():
        possible_count *= len(choices)
    assert possible_count == 320
    for index, params in enumerate(product(*PARAMETERS.values()), 1):
        case = case_data(index, *params, pi_lo, pi_hi)
        cases.append(case)
        if case["survives_all_three_inclusive_comparisons"]:
            break
    survivors = [case for case in cases if case["survives_all_three_inclusive_comparisons"]]
    assert len(survivors) <= 1
    assert not survivors or survivors[0] is cases[-1]
    equality_cases = [case["ordinal"] for case in cases
                      if any(block["equality_modes"] for block in case["blocks"].values())]
    data = {
        "status": "Exact rational arithmetic for upper comparison counts; no domain spectrum.",
        "lexicographic_order": list(PARAMETERS),
        "ordered_parameter_lists": {key: [str(x) for x in value]
                                    for key, value in PARAMETERS.items()},
        "possible_cases": possible_count, "visited_cases": len(cases),
        "unvisited_cases": possible_count-len(cases),
        "stop_reason": "first inclusive-comparison survivor" if survivors else "all cases excluded",
        "first_survivor_ordinal": survivors[0]["ordinal"] if survivors else None,
        "pi_certificate": {
            "identity": "pi=16*atan(1/5)-4*atan(1/239)",
            "atan_lower_even_term_counts": {"1/5": 12, "1/239": 4},
            "strict_rational_interval": [str(pi_lo), str(pi_hi)],
            "width": str(pi_hi-pi_lo),
        },
        "cases_containing_threshold_equalities": equality_cases,
        "cases": cases,
    }
    output = Path(__file__).with_name("screen_exact.json")
    output.write_text(json.dumps(data, indent=2)+"\n")
    summary_output = Path(__file__).with_name("screen_summary.csv")
    with summary_output.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["ordinal", *PARAMETERS, "original_area", "budget_coefficient_of_pi",
                         "target_rank", "cuts_strict", "cuts_inclusive", "fill_strip_strict",
                         "fill_strip_inclusive", "fill_chambers_strict", "fill_chambers_inclusive",
                         "rank_minus_best_inclusive_bound", "survives"])
        for case in cases:
            counts = case["upper_counts"]
            writer.writerow([case["ordinal"], *case["parameters"].values(),
                             case["original_area"], case["budget_coefficient_of_pi"],
                             case["target_rank"],
                             *[counts[name][key] for name in counts for key in ("strict", "inclusive")],
                             case["target_rank"]-min(v["inclusive"] for v in counts.values()),
                             case["survives_all_three_inclusive_comparisons"]])
    summary = {key: data[key] for key in ("visited_cases", "unvisited_cases", "stop_reason", "first_survivor_ordinal")}
    if survivors:
        case = survivors[0]
        summary.update({"survivor_parameters": case["parameters"],
                        "original_area": case["original_area"],
                        "target_rank": case["target_rank"],
                        "counts": {name: {key: value[key] for key in ("strict", "inclusive")}
                                   for name, value in case["upper_counts"].items()}})
    summary["output"] = str(output)
    summary["summary_output"] = str(summary_output)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
