#!/usr/bin/env python3
"""Exact rational checks for HODGE_OBSTRUCTION.md; writes only to stdout.

This verifies finite geometric specimens and the arithmetic of the displayed
integrals. It is not a Lean proof of the Sobolev or spectral arguments.
"""

from fractions import Fraction as F
import json


def rectangle_area(rect):
    x0, x1, y0, y1 = rect
    assert x0 < x1 and y0 < y1
    return (x1 - x0) * (y1 - y0)


def overlap_area(left, right):
    return (max(F(0), min(left[1], right[1]) - max(left[0], right[0]))
            * max(F(0), min(left[3], right[3]) - max(left[2], right[2])))


def check_geometry(m):
    d, w = F(1, 2 * m), F(1, 64 * m * m)
    square = (F(0), F(1), F(0), F(1))
    rooms, corridors = [], []
    for j in range(1, m + 1):
        y = F(2 * j - 1, 2 * m)
        room = (F(5, 4), F(5, 4) + d, y - d / 2, y + d / 2)
        corridor = (1 - w, F(5, 4) + w, y - w / 2, y + w / 2)
        assert 0 < room[2] < room[3] < 1
        assert room[1] < 2
        assert overlap_area(room, square) == 0
        assert overlap_area(corridor, square) == w * w
        assert overlap_area(corridor, room) == w * w
        rooms.append(room)
        corridors.append(corridor)
    for j in range(m):
        for k in range(j + 1, m):
            for a in (rooms[j], corridors[j]):
                for b in (rooms[k], corridors[k]):
                    assert a[3] < b[2]
    area = 1 + sum(rectangle_area(r) + rectangle_area(c)
                   - overlap_area(c, square) - overlap_area(c, r)
                   for r, c in zip(rooms, corridors))
    assert area == 1 + F(65, 256 * m)
    assert area <= F(321, 256)
    # Exact antiderivatives over the ramp interval of length 1/4.
    energy = w * 16 * F(1, 4)
    mass = d * d + w * 16 * F(1, 4) ** 3 / 3
    assert energy == 4 * w
    assert mass == d * d + w / 12
    assert energy / mass == F(48, 193) < F(1, 4)
    # Published elementary pi enclosure is an analytic input, not computed here.
    phase_budget_upper = area * F(22, 7) / 2
    assert phase_budget_upper < 2
    return {"rooms": m, "room_side": str(d), "corridor_width": str(w),
            "exact_area": str(area), "trial_mass": str(mass),
            "trial_energy": str(energy), "trial_quotient": str(energy / mass),
            "phase_budget_upper_using_pi_lt_22_over_7": str(phase_budget_upper)}


def check_weight(theta):
    threshold = 4 + 1 / theta
    m = threshold.numerator // threshold.denominator + 1
    assert m > threshold
    lower = 1 + theta * (m - 1)
    upper = 2 + 3 * theta
    assert lower > upper
    return {"theta": str(theta), "rooms": m,
            "mixed_count_lower": str(lower),
            "proposed_right_side_strict_upper": str(upper),
            "positive_margin": str(lower - upper)}


if __name__ == "__main__":
    print(json.dumps({
        "status": "exact rational finite checks passed; analytic proof separate",
        "geometry_specimens": [check_geometry(m) for m in (1, 2, 5, 10, 100)],
        "weight_witnesses": [check_weight(theta) for theta in (F(1), F(1, 2), F(1, 100))],
        "unverified_by_program": ["Sobolev gluing", "simple connectivity", "Lipschitz boundary",
                                  "spectral min-max", "domain monotonicity", "pi enclosure",
                                  "any Lean theorem", "full Dirichlet Polya conjecture"]
    }, indent=2))
