#!/usr/bin/env python3
"""Exact separated-mode arithmetic; no eigenvalue solver or interval search."""
from fractions import Fraction as F
import json
from pathlib import Path


def modes(width, height, vertical):
    """Every strict mode below e=27; x has Dirichlet endpoints."""
    result = []
    q = 1 if vertical == "DD" else 0
    while True:
        v = F(q) if vertical in ("DD", "NN") else F(2*q+1, 2)
        vertical_energy = v*v/(height*height)
        if vertical_energy >= 27:
            break
        p = 1
        while F(p*p)/(width*width)+vertical_energy < 27:
            result.append([p, q, str(F(p*p)/(width*width)+vertical_energy)])
            p += 1
        assert F(p*p)/(width*width)+vertical_energy != 27, "threshold pole"
        q += 1
    return result


def arctan_sum(x, n):
    return sum(((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(n+1)), F(0))


L, w, d, a, b = 4, F(3, 5), F(2, 5), F(1, 5), F(1, 10)
A = L*(1+w*d+2*a*b)
specs = {
    "strip_DD": (F(L), F(1), "DD"),
    "chamber_DD": (w, d, "DD"),
    "neck_DD": (a, b, "DD"),
    "strip_DN": (F(L), F(1), "DN"),
    "chamber_DN": (w, d, "DN"),
    "neck_NN": (a, b, "NN"),
    "filled_strip_DN": (F(L), 1+b, "DN"),
    "down_filled_chamber_DN": (w, d+b, "DN"),
}
data = {name: modes(*args) for name, args in specs.items()}
count = {name: len(rows) for name, rows in data.items()}
separated = count["strip_DD"] + L*count["chamber_DD"] + 2*L*count["neck_DD"]
direct_upper = count["strip_DN"] + L*count["chamber_DN"] + 2*L*count["neck_NN"]
filled_strip_upper = count["filled_strip_DN"] + L*count["chamber_DN"]
filled_chamber_upper = count["strip_DN"] + L*count["down_filled_chamber_DN"]
pi_lo = 16*arctan_sum(F(1, 5), 5)-4*arctan_sum(F(1, 239), 4)
pi_hi = 16*arctan_sum(F(1, 5), 4)-4*arctan_sum(F(1, 239), 5)
budget_lo, budget_hi = A*27*pi_lo/4, A*27*pi_hi/4
assert A == F(128, 25)
assert (separated, direct_upper, filled_strip_upper, filled_chamber_upper) == (81, 110, 111, 102)
assert 108 < budget_lo < budget_hi < 109
assert filled_chamber_upper < budget_lo
result = {
    "status": "exact separated and relaxed-mode arithmetic; no full domain spectrum computed",
    "parameters": {"L": L, "w": str(w), "d": str(d), "a": str(a), "b": str(b), "E_over_pi_squared": 27, "area": str(A)},
    "full_modes_per_piece": data,
    "piece_counts": count,
    "repetitions": {"strip": 1, "chamber": L, "neck": 2*L},
    "full_separated_DD_count": separated,
    "upper_counts": {"direct_Neumann_cuts": direct_upper, "fill_neck_layer_into_strip": filled_strip_upper, "fill_under_each_chamber": filled_chamber_upper},
    "pi_interval": [str(pi_lo), str(pi_hi)],
    "Weyl_budget_interval": [str(budget_lo), str(budget_hi)],
    "threshold_target_rank": 109,
    "threshold_endpoint_check": "no separated or comparison level equals 27*pi^2",
    "conclusion": "down-filled-chamber comparison excludes the proposed threshold surplus; geometric comparison is documented in STRATEGY_RECOMMENDATION.md",
}
out = Path(__file__).with_name("changed_candidate_check.json")
out.write_text(json.dumps(result, indent=2)+"\n")
print(json.dumps({"counts": [separated, direct_upper, filled_strip_upper, filled_chamber_upper], "budget_between": [108, 109], "output": str(out)}))
