#!/usr/bin/env python3
"""Exact local flow certificates for one- and two-layer weighted hulls.

The radius-one certificate gives q < 7/18; radius two gives q < 19/30.
Both verify all subsets at once through a bounded edge-flow calibration.
The script also checks the optional q=38911/61440, s=1/977 comparison.
It does not measure or certify the runtime of the complete 99% enumeration.
All acceptance arithmetic is integer/rational and remains active under -O.
"""

from argparse import ArgumentParser
from fractions import Fraction as F
from math import isqrt
from time import perf_counter
import json


DIRECTIONS = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def distance(vertex):
    i, j = vertex
    return max(abs(i), abs(j), abs(i + j))


def graph_ball(radius):
    return [(i, j) for i in range(-radius, radius + 1)
            for j in range(-radius, radius + 1)
            if distance((i, j)) <= radius]


def flow_certificate(radius):
    require(radius in (1, 2), "only the two proved radii are implemented")
    vertices = graph_ball(radius)
    vertex_set = set(vertices)
    outside_degree = {}
    for vertex in vertices:
        i, j = vertex
        outside_degree[vertex] = sum(
            (i + di, j + dj) not in vertex_set for di, dj in DIRECTIONS
        )

    if radius == 1:
        denominator, total_outward = 7, 18
    else:
        denominator, total_outward = 19, 30
    require(len(vertices) == denominator, "unexpected ball size")
    require(sum(outside_degree.values()) == total_outward,
            "unexpected outward edge count")

    def forward_numerator(source, target):
        if radius == 1:
            return 3 if source != (0, 0) and target == (0, 0) else 0
        rs, rt = distance(source), distance(target)
        if rs == 1 and rt == 0:
            return 5
        if rs == 2 and outside_degree[source] == 3 and rt == 1:
            return 19
        if rs == 2 and outside_degree[source] == 2 and rt == 1:
            return 8
        if (rs == rt == 2 and outside_degree[source] == 3
                and outside_degree[target] == 2):
            return 4
        return 0

    divergence = {vertex: 0 for vertex in vertices}
    flow_edges = []
    edge_count = 0
    for source in vertices:
        i, j = source
        for di, dj in DIRECTIONS:
            target = (i + di, j + dj)
            if target not in vertex_set or not source < target:
                continue
            edge_count += 1
            numerator = (
                forward_numerator(source, target)
                - forward_numerator(target, source)
            )
            require(abs(numerator) <= denominator, "flow exceeds unit capacity")
            divergence[source] += numerator
            divergence[target] -= numerator
            if numerator:
                flow_edges.append({
                    "source": source, "target": target,
                    "numerator": numerator, "denominator": denominator,
                })
    for vertex in vertices:
        require(divergence[vertex] == (
            denominator * outside_degree[vertex] - total_outward
        ), f"incorrect divergence at {vertex}")
    require(sum(divergence.values()) == 0, "unbalanced total divergence")
    return {
        "radius": radius, "vertices": len(vertices),
        "internal_edges": edge_count, "outward_edges": total_outward,
        "deletion_boundary_per_cell_upper": str(F(total_outward, denominator)),
        "strict_locality_weight_upper": str(F(denominator, total_outward)),
        "all_edge_capacities_verified": True,
        "all_vertex_divergences_verified": True,
        "nonzero_flows": flow_edges,
    }


def verify():
    started = perf_counter()
    radius_one = flow_certificate(1)
    radius_two = flow_certificate(2)
    q_old, s_old = F(6, 19), F(1, 640)
    q_new, s_new = F(38911, 61440), F(1, 977)
    require(0 < q_new < F(19, 30), "optional q is outside the locality range")

    # pi*(C_new-C_old)=d0+sqrt(3)*d1.  Certify negativity by squaring
    # only after checking the signs of the two rational coefficients.
    d0 = 3 * (s_new - s_old)
    d1 = 6 * (q_new * s_new - q_old * s_old) + F(3, 8) * (
        (1 + 8 * q_new) * s_new**2 - (1 + 8 * q_old) * s_old**2
    )
    require(d0 < 0 < d1, "unexpected geometric-loss comparison signs")
    require(3 * d1**2 < d0**2, "optional geometric loss is not smaller")
    require(6 * s_new < 4 * s_old, "optional outer-support radius grew")

    hole_checks = []
    for cells in range(1, 19):
        argument = 12 * cells - 3
        root = isqrt(argument)
        if root * root < argument:
            root += 1
        minimum_even_boundary = 2 * root
        require(F(cells) < q_new * minimum_even_boundary,
                f"a hole with {cells} cells is not forced filled")
        hole_checks.append({"cells": cells,
                            "boundary_lower": minimum_even_boundary})
    require(19 - 30 * q_new == F(1, 2048), "wrong stable 19-cell hole cost")
    # Show that the next coarser reciprocal-integer mesh does not meet
    # this same geometric-loss comparison.
    s_coarser = F(1, 976)
    e0 = 3 * (s_coarser - s_old)
    e1 = 6 * (q_new * s_coarser - q_old * s_old) + F(3, 8) * (
        (1 + 8 * q_new) * s_coarser**2
        - (1 + 8 * q_old) * s_old**2
    )
    require(e0 < 0 < e1 and 3 * e1**2 > e0**2,
            "the claimed failure of side 1/976 is not certified")
    # sqrt(3)>17/10, Ac<50 million, and E=(denominator/a_s)*Phi.
    require(F(17, 10)**2 < 3, "invalid sqrt(3) lower bound")
    active_cost_upper = F(q_new.denominator * 50_000_000 * 20 * 977**2, 51)
    active_cost_integer_max = active_cost_upper.numerator // active_cost_upper.denominator
    require(active_cost_upper < 2**60, "active integer objective exceeds 60 bits")
    return {
        "accepted": True,
        "scope": "local hull certificates and an optional parameter comparison",
        "acceptance_arithmetic": "exact integers and rational numbers",
        "one_layer": radius_one,
        "two_layers": radius_two,
        "optional_parameters": {"q": str(q_new), "s": str(s_new)},
        "smaller_geometric_loss_certified": True,
        "loss_difference_rational_part": str(d0),
        "loss_difference_sqrt3_coefficient": str(d1),
        "smaller_support_radius_certified": True,
        "fine_cell_density_multiplier": str((s_old / s_new)**2),
        "minimum_stable_hole_cells": 19,
        "nineteen_cell_hole_deficit_cell_units": str(19 - 30 * q_new),
        "nineteen_cell_hole_deficit_integer_units":
            19 * q_new.denominator - 30 * q_new.numerator,
        "minimum_stable_hole_area_multiplier_vs_default_six_cell_hole":
            str(F(19, 6) * (s_new / s_old)**2),
        "reciprocal_integer_side_976_fails_same_loss_comparison": True,
        "active_integer_cost_max_from_50million_cap": active_cost_integer_max,
        "active_integer_cost_bits": active_cost_integer_max.bit_length(),
        "small_hole_checks": hole_checks,
        "two_layer_bag_binary_states_upper": 64,
        "elapsed_seconds_diagnostic_only": perf_counter() - started,
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", help="write the full certificate as JSON")
    args = parser.parse_args()
    result = verify()
    if args.output:
        with open(args.output, "w", encoding="utf-8") as handle:
            json.dump(result, handle, indent=2)
            handle.write("\n")
    summary = {key: value for key, value in result.items()
               if key not in ("one_layer", "two_layers", "small_hole_checks")}
    summary["one_layer_range"] = result["one_layer"]["strict_locality_weight_upper"]
    summary["two_layer_range"] = result["two_layers"]["strict_locality_weight_upper"]
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
