#!/usr/bin/env python3
"""Independent exact audit of only the prescribed screen's visited prefix.

No audited source code is imported or executed. Enumerate an integer ellipse
inside independent axis cutoffs, compare every retained mode and tail receipt,
and use a separately chosen Machin interval for the original-area rank.
"""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import isqrt
from pathlib import Path
import json


HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent
PARAMETERS = [
    [4, 8], [Q(3, 5), Q(4, 5)],
    [Q(3, 10), Q(2, 5), Q(3, 5), Q(4, 5)],
    [Q(1, 10), Q(1, 5)], [Q(1, 20), Q(1, 10)],
    [20, 27, 30, 40, 60],
]
KEYS = ["L", "w", "d", "a", "b", "e"]


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def pi_bounds():
    # Sixteen alternating terms give a lower atan bound; seventeen an upper.
    def interval(den):
        lo = sum((Q((-1)**j, (2*j+1)*den**(2*j+1))
                  for j in range(16)), Q())
        return lo, lo + Q(1, 33*den**33)
    xlo, xhi = interval(5)
    ylo, yhi = interval(239)
    return 16*xlo-4*yhi, 16*xhi-4*ylo


def ellipse(width, height, bc, energy):
    """DD horizontal; DN vertical uses positive odd t=2q+1.

    Clear denominators before testing each mode. Axis-wise integer square
    roots give an independent finite rectangular enclosure of the ellipse.
    """
    u, v = width.numerator, width.denominator
    r, s = height.numerator, height.denominator
    factor = 4 if bc == "DN" else 1
    pmax = isqrt((energy*u*u)//(v*v))
    tmax = isqrt((factor*energy*r*r)//(s*s))
    ts = range(1, tmax+1, 2) if bc == "DN" else range(tmax+1)
    denominator = factor*u*u*r*r
    threshold = energy*denominator
    strict, equal = [], []
    for p in range(1, pmax+1):
        for t in ts:
            numerator = factor*r*r*v*v*p*p + u*u*s*s*t*t
            if numerator <= threshold:
                q = (t-1)//2 if bc == "DN" else t
                mode = (p, q, str(Q(numerator, denominator)))
                (strict if numerator < threshold else equal).append(mode)
    # First omitted coordinate independently exceeds the selected energy.
    assert Q((pmax+1)**2, 1)/width**2 > energy
    next_t = (tmax+1 if tmax % 2 == 0 else tmax+2) if bc == "DN" else tmax+1
    assert Q(next_t*next_t, factor)/height**2 > energy
    return {"strict": sorted(strict), "equal": sorted(equal),
            "axis_cutoffs": [pmax, tmax]}


def source_modes(block, key):
    return sorted((x["p"], x["q"], str(Q(x["lambda_over_pi_squared"])))
                  for x in block[key])


def verify_block(block, width, height, bc, e):
    fresh = ellipse(width, height, bc, e)
    assert Q(block["width"]) == width and Q(block["height"]) == height
    assert block["horizontal_bc"] == "DD" and block["vertical_bc"] == bc
    assert source_modes(block, "strict_modes") == fresh["strict"]
    assert source_modes(block, "equality_modes") == fresh["equal"]
    assert block["strict_count"] == len(fresh["strict"])
    assert block["inclusive_count"] == len(fresh["strict"])+len(fresh["equal"])

    def level(p, q):
        t = Q(2*q+1, 2) if bc == "DN" else Q(q)
        return Q(p*p)/width**2+t*t/height**2

    modes = fresh["strict"]+fresh["equal"]
    qmax = max((q for p, q, value in modes), default=-1)
    assert len(block["rows"]) == qmax+1
    for q, receipt in enumerate(block["rows"]):
        ps = sorted(p for p, row, value in modes if row == q)
        assert ps == list(range(1, len(ps)+1))
        assert receipt["q"] == q
        assert receipt["inclusive_count"] == len(ps)
        assert receipt["first_omitted_p"] == len(ps)+1
        omitted = level(len(ps)+1, q)
        assert Q(receipt["first_omitted_level"]) == omitted > e
    tail = block["vertical_tail"]
    assert tail["first_omitted_q"] == qmax+1
    assert Q(tail["p_1_level"]) == level(1, qmax+1) > e
    return fresh


def main():
    data = json.loads((SOURCE / "screen_exact.json").read_text())
    assert data["lexicographic_order"] == KEYS
    assert data["ordered_parameter_lists"] == dict(zip(KEYS, [[str(x) for x in ps] for ps in PARAMETERS]))
    all_parameters = list(product(*PARAMETERS))
    assert data["possible_cases"] == len(all_parameters) == 320
    assert len(data["cases"]) == data["visited_cases"]
    assert data["unvisited_cases"] == 320-len(data["cases"])
    lower, upper = pi_bounds()
    source_lower, source_upper = map(Q, data["pi_certificate"]["strict_rational_interval"])
    assert source_lower < lower < upper < source_upper
    results, equalities, survivors = [], [], []
    for index, case in enumerate(data["cases"]):
        L, w, d, a, b, e = all_parameters[index]
        assert case["ordinal"] == index+1
        assert case["parameters"] == dict(zip(KEYS, [L, str(w), str(d), str(a), str(b), e]))
        left, right = (1-w)/2, (1+w)/2
        necks = [[Q(1, 2)+sign*w/4-a/2, Q(1, 2)+sign*w/4+a/2] for sign in [-1, 1]]
        assert 0 < left < necks[0][0] < necks[0][1] < necks[1][0] < necks[1][1] < right < 1
        assert 0 < 2*a < w < 1 and d > 0 and b > 0
        geometry = case["geometry_in_cell_0"]
        assert geometry == {
            "chamber_x": [str(left), str(right)], "chamber_y": [str(1+b), str(1+b+d)],
            "neck_x": [[str(x) for x in neck] for neck in necks], "neck_y": ["1", str(1+b)],
            "translation_indices": list(range(L)), "base_strip": [["0", str(L)], ["0", "1"]],
        }
        area = L + L*w*d + 2*L*a*b
        coefficient = area*e/4
        assert Q(case["original_area"]) == area
        assert Q(case["budget_coefficient_of_pi"]) == coefficient
        blo, bhi = coefficient*lower, coefficient*upper
        floor = blo.numerator//blo.denominator
        assert floor < blo < bhi < floor+1
        assert case["target_rank"] == floor+1
        assert list(map(Q, case["budget_rational_interval"])) == [coefficient*source_lower, coefficient*source_upper]
        specs = {
            "strip": (Q(L), Q(1), "DN"), "chamber": (w, d, "DN"),
            "neck": (a, b, "NN"), "filled_strip": (Q(L), 1+b, "DN"),
            "filled_chamber": (w, d+b, "DN"),
        }
        fresh = {name: verify_block(case["blocks"][name], *spec, e) for name, spec in specs.items()}
        assert set(case["blocks"]) == set(specs)
        combinations = {
            "original_cuts": {"strip": 1, "chamber": L, "neck": 2*L},
            "fill_whole_neck_layer": {"filled_strip": 1, "chamber": L},
            "fill_beneath_chambers": {"strip": 1, "filled_chamber": L},
        }
        counts = {}
        for name, summands in combinations.items():
            strict = sum(len(fresh[p]["strict"])*m for p, m in summands.items())
            equal = sum(len(fresh[p]["equal"])*m for p, m in summands.items())
            expected = {"pieces_with_multiplicities": summands, "strict": strict,
                        "inclusive": strict+equal, "threshold_equalities_with_multiplicity": equal,
                        "excludes_inclusive_surplus": strict+equal <= floor,
                        "excludes_strict_surplus": strict <= floor}
            assert case["upper_counts"][name] == expected
            counts[name] = strict+equal
        assert set(case["upper_counts"]) == set(combinations)
        if any(fresh[p]["equal"] for p in fresh):
            equalities.append(index+1)
        survives = min(counts.values()) > floor
        assert case["survives_all_three_inclusive_comparisons"] == survives
        if survives:
            survivors.append(index+1)
            assert index+1 == len(data["cases"]), "Constructor did not stop at first survivor"
        results.append({"ordinal": index+1, "parameters": case["parameters"], "area": str(area),
                        "rank": floor+1, "inclusive_counts": counts,
                        "rank_minus_best_count": floor+1-min(counts.values()),
                        "mode_hashes": {p: sha256(json.dumps(fresh[p], sort_keys=True).encode()).hexdigest() for p in fresh}})
    assert data["cases_containing_threshold_equalities"] == equalities
    assert data["first_survivor_ordinal"] == (survivors[0] if survivors else None)
    assert data["stop_reason"] == ("first inclusive-comparison survivor" if survivors else "all cases excluded")
    if not survivors:
        assert len(data["cases"]) == 320
    output = {
        "status": "All retained modes, equalities, tails, geometry, exact areas, ranks, and counts independently reproduced",
        "source_hashes": {name: digest(SOURCE / name) for name in ["RESULT.md", "check_screen.py", "screen_exact.json"]},
        "independent_pi_interval": [str(lower), str(upper)],
        "visited_cases": len(results), "equality_cases": equalities, "survivors": survivors,
        "minimum_rank_minus_best_count": min(r["rank_minus_best_count"] for r in results),
        "exclusion_counts_by_comparison": {key: sum(r["inclusive_counts"][key] < r["rank"] for r in results) for key in combinations},
        "rows": results,
    }
    (HERE / "independent_exact.json").write_text(json.dumps(output, indent=2)+"\n")
    print(json.dumps({k: v for k, v in output.items() if k not in ["rows", "independent_pi_interval", "source_hashes"]}, indent=2))


if __name__ == "__main__":
    main()
