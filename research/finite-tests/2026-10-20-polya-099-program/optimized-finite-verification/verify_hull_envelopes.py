#!/usr/bin/env python3
"""Exact finite checks for the default weighted hull and regional envelopes.

This is a collection of local correctness checks, not the universal search.
The independent exhaustive routine visits every ambient superset.  Acceptance
uses explicit require() calls, so every check remains active under python -O.
Only the Python standard library is needed.  The neighboring current global
parameter module supplies the rational pi enclosure and square-count routine.
"""

import argparse
import heapq
import json
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from time import perf_counter

from verify_global_parameters import pi_bounds, square_count_from_pi


DIRS = ((1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1))


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def neighbors(v):
    x, y = v
    return {(x + dx, y + dy) for dx, dy in DIRS}


def boundary(cells):
    return sum(len(neighbors(v) - cells) for v in cells)


def energy(cells):
    return 19 * len(cells) + 6 * boundary(cells)


def connected(cells):
    if not cells:
        return False
    seen = {next(iter(cells))}
    frontier = list(seen)
    while frontier:
        v = frontier.pop()
        for w in (neighbors(v) & cells) - seen:
            seen.add(w)
            frontier.append(w)
    return seen == cells


def plus(a, b):
    return a[0] + b[0], a[1] + b[1]


def maximal_hull(seed):
    """Exact degree-two elimination for a nonempty connected mandatory seed.

    The primary objective is 19*n+6*b.  The secondary objective maximizes
    occupied cardinality and therefore selects the largest minimizer.  The
    proved one-ring and outerplanar reductions justify this finite graph.
    No convex-support preprocessing is used in this implementation.
    """
    seed = set(seed)
    require(connected(seed), "The fast hull requires a connected nonempty seed")
    ring = set().union(*(neighbors(v) for v in seed)) - seed
    adj = {v: neighbors(v) & ring for v in ring}
    unary = {}
    for v in ring:
        occupied = len(neighbors(v) & seed)
        exterior = len(neighbors(v) - (seed | ring))
        unary[v] = [(0, 0), (19 + 6*(exterior - occupied), -1)]
    pair = {}
    for v in ring:
        for w in adj[v]:
            if v < w:
                pair[v, w] = [(6*abs(i-j), 0)
                              for i in (0, 1) for j in (0, 1)]

    def edge_score(v, x, w, y):
        return pair[v, w][2*x+y] if v < w else pair[w, v][2*y+x]

    heap = [v for v in ring if len(adj[v]) <= 2]
    heapq.heapify(heap)
    records = []
    constant = (0, 0)
    while adj:
        while heap:
            v = heapq.heappop(heap)
            if v in adj and len(adj[v]) <= 2:
                break
        else:
            raise ArithmeticError("Outerplanar elimination invariant failed")
        ns = sorted(adj[v])
        values, choices = [], []
        for mask in range(1 << len(ns)):
            bits = [(mask >> (len(ns)-1-j)) & 1 for j in range(len(ns))]
            candidates = []
            for x in (0, 1):
                value = unary[v][x]
                for w, y in zip(ns, bits):
                    value = plus(value, edge_score(v, x, w, y))
                candidates.append(value)
            x = min((0, 1), key=lambda z: (candidates[z], z))
            values.append(candidates[x])
            choices.append(x)
        records.append((v, ns, choices))
        for w in ns:
            del pair[min(v, w), max(v, w)]
            adj[w].remove(v)
        del adj[v]
        del unary[v]
        if not ns:
            constant = plus(constant, values[0])
        elif len(ns) == 1:
            w = ns[0]
            unary[w] = [plus(unary[w][j], values[j]) for j in (0, 1)]
        else:
            w, z = ns
            old = pair.get((w, z), [(0, 0)]*4)
            pair[w, z] = [plus(old[j], values[j]) for j in range(4)]
            adj[w].add(z)
            adj[z].add(w)
        for w in ns:
            if len(adj[w]) <= 2:
                heapq.heappush(heap, w)
    assigned = {}
    for v, ns, choices in reversed(records):
        mask = 0
        for w in ns:
            mask = 2*mask + assigned[w]
        assigned[v] = choices[mask]
    result = seed | {v for v, x in assigned.items() if x}
    require(energy(result) == energy(seed) + constant[0],
            "Hull backtracking does not reproduce its optimum")
    return result


def exhaustive_hull(seed, ambient):
    """Independent Gray-code enumeration of every ambient superset.

    Flipping a cell with d occupied neighbors changes 19*n+6*b by
    +(55-12*d) when adding it and by the opposite quantity when removing it.
    All six neighbors enter this formula, including those outside ambient.
    """
    seed, ambient = set(seed), set(ambient)
    require(seed <= ambient, "Exhaustive seed lies outside its ambient set")
    vertices = sorted(ambient)
    index = {v: i for i, v in enumerate(vertices)}
    masks = [sum(1 << index[w] for w in neighbors(v) & ambient)
             for v in vertices]
    chosen = sum(1 << index[v] for v in seed)
    free = [index[v] for v in vertices if v not in seed]
    cost = energy(seed)
    best = (cost, -chosen.bit_count())
    best_mask = chosen
    gray_previous = 0
    for n in range(1, 1 << len(free)):
        gray = n ^ (n >> 1)
        change = gray ^ gray_previous
        i = free[change.bit_length()-1]
        occupied_neighbors = (chosen & masks[i]).bit_count()
        if chosen & (1 << i):
            cost += -55 + 12*occupied_neighbors
        else:
            cost += 55 - 12*occupied_neighbors
        chosen ^= 1 << i
        candidate = (cost, -chosen.bit_count())
        if candidate < best:
            best, best_mask = candidate, chosen
        gray_previous = gray
    result = {v for i, v in enumerate(vertices) if best_mask & (1 << i)}
    require(energy(result) == best[0], "Gray-code optimum energy mismatch")
    return result


def cross(o, a, b):
    return (a[0]-o[0])*(b[1]-o[1]) - (a[1]-o[1])*(b[0]-o[0])


def convex_vertices(points):
    """Exact counterclockwise hull in integer axial coordinates."""
    points = sorted(set(points))
    if len(points) <= 1:
        return points
    lower, upper = [], []
    for p in points:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 0:
            lower.pop()
        lower.append(p)
    for p in reversed(points):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 0:
            upper.pop()
        upper.append(p)
    return lower[:-1] + upper[:-1]


def subsets(vertices):
    vertices = sorted(vertices)
    for mask in range(1 << len(vertices)):
        yield {v for i, v in enumerate(vertices) if mask & (1 << i)}


def external_edges(cells, ambient):
    return sum(len(neighbors(v) - ambient) for v in cells)


def deficit(cells, ambient):
    return 19*len(cells) - 6*boundary(cells) + 12*external_edges(cells, ambient)


def run_checks():
    started = perf_counter()
    ambient = {(x, y) for x in range(-2, 3) for y in range(-2, 3)
               if max(abs(x), abs(y), abs(x+y)) <= 2}
    require(len(ambient) == 19, "Wrong radius-two ambient size")
    around = sorted(neighbors((0, 0)))
    seeds = [{(0, 0)} | set(c) for c in combinations(around, 3)]
    comparisons = []
    for seed in seeds:
        hull = maximal_hull(seed)
        require(hull == exhaustive_hull(seed, ambient),
                "Fast hull and independent exhaustive hull disagree")
        require(maximal_hull(hull) == hull, "Hull is not idempotent")
        ring = set().union(*(neighbors(v) for v in seed))
        require(hull <= seed | ring, "Hull violates one-ring locality")
        require(convex_vertices(hull) == convex_vertices(seed),
                "Hull changed its exact convex support")
        comparisons.append({"seed": sorted(seed), "hull": sorted(hull),
                            "integer_energy": energy(hull)})
    require(len(comparisons) >= 16, "Too few connected-seed comparisons")

    # All proper remaining subholes of the stable six-cell motif have smaller
    # deletion deficit, hence every nonempty filling has strictly positive cost.
    micro = {(0, 0)} | set(around[:-1])
    require(len(micro) == 6 and boundary(micro) == 18,
            "Wrong six-cell stable-hole geometry")
    whole_deficit = 19*len(micro) - 6*boundary(micro)
    proper_deficits = [19*len(rem) - 6*boundary(rem)
                       for rem in subsets(micro) if rem != micro]
    require(whole_deficit == 6 and len(proper_deficits) == 63,
            "Wrong full-hole deficit or subset count")
    require(all(d < whole_deficit for d in proper_deficits),
            "A nonempty filling of the six-cell hole is not costly")

    # Closed envelope V: every seed below contains its outer ring.  Exhaustive
    # hulls also permit disconnected seeds; the fast hull is checked only when
    # its connected-seed premise holds.
    require(maximal_hull(ambient) == ambient, "Envelope is not a fixed point")
    core = [(0, 0)] + around
    regions = [set(w) for w in subsets(core)]
    capacities = []
    boundary_identities = 0
    connected_capacity_checks = 0
    for W in regions:
        seed = ambient - W
        hull = exhaustive_hull(seed, ambient)
        capacity = energy(ambient) - energy(hull)
        direct_max = max(deficit(S, ambient) for S in subsets(W))
        require(capacity == direct_max >= 0, "Regional capacity identity failed")
        for S in subsets(W):
            require(boundary(ambient-S) == boundary(ambient) + boundary(S)
                    - 2*external_edges(S, ambient),
                    "Regional perimeter identity failed")
            boundary_identities += 1
        if connected(seed):
            require(maximal_hull(seed) == hull, "Connected regional hull mismatch")
            require(maximal_hull(hull) == hull, "Regional hull is not idempotent")
            require(convex_vertices(hull) == convex_vertices(seed),
                    "Regional hull changed exact convex support")
            ring = set().union(*(neighbors(v) for v in seed))
            require(hull <= seed | ring, "Regional hull violates one-ring locality")
            connected_capacity_checks += 1
        capacities.append(capacity)
    # subsets() uses sorted(core), so list index is exactly the occupancy mask.
    supermodular_checks = interface_checks = additive_checks = 0
    for i, Wi in enumerate(regions):
        for j, Wj in enumerate(regions):
            require(capacities[i] + capacities[j]
                    <= capacities[i & j] + capacities[i | j],
                    "Regional capacity supermodularity failed")
            if i & j == i:
                require(capacities[i] <= capacities[j],
                        "Regional capacity monotonicity failed")
            supermodular_checks += 1
            if not (i & j):
                edges = sum(len(neighbors(v) & Wj) for v in Wi)
                low = capacities[i] + capacities[j]
                require(low <= capacities[i | j] <= low + 12*edges,
                        "Regional interface charge failed")
                interface_checks += 1
                if edges == 0:
                    require(capacities[i | j] == low,
                            "Separated regional capacities are not additive")
                    additive_checks += 1

    # A second family touches the exterior and exercises the +12*e(S,V^c)
    # correction, which vanishes for every region in the interior family.
    boundary_core = {(2, 0), (2, -1), (1, 1), (1, 0), (0, 0)}
    require(boundary_core <= ambient, "Boundary test region is invalid")
    exterior_capacity_checks = exterior_identity_checks = 0
    nonzero_exterior_terms = 0
    for W in subsets(boundary_core):
        hull = exhaustive_hull(ambient-W, ambient)
        capacity = energy(ambient) - energy(hull)
        require(capacity == max(deficit(S, ambient) for S in subsets(W)),
                "Exterior-corrected regional capacity identity failed")
        exterior_capacity_checks += 1
        for S in subsets(W):
            e = external_edges(S, ambient)
            require(boundary(ambient-S) == boundary(ambient) + boundary(S) - 2*e,
                    "Exterior-corrected perimeter identity failed")
            exterior_identity_checks += 1
            nonzero_exterior_terms += bool(e)
    require(nonzero_exterior_terms > 0, "Exterior correction was never exercised")

    pi_lo, pi_hi = pi_bounds()
    require(F(3) < pi_lo < pi_hi < F(22, 7), "Invalid rational pi enclosure")
    counts = {}
    for side, expected in ((500, 19740), (6830, 3710007)):
        lo = square_count_from_pi(side, pi_hi)
        hi = square_count_from_pi(side, pi_lo)
        require(lo == hi == expected, "Current square-count certificate failed")
        counts[str(side)] = {"lower": lo, "upper": hi}
    return {
        "scope": "Exact local hull and envelope checks; not the universal search",
        "integer_objective": "19*n + 6*b",
        "ambient_cells_per_seed_comparison": len(ambient),
        "connected_seed_comparisons": len(comparisons),
        "supersets_per_seed_comparison": 1 << 15,
        "seed_results": comparisons,
        "idempotence_one_ring_and_convex_support": "passed",
        "six_cell_stable_hole": {"cells": 6, "boundary_edges": 18,
            "integer_deficit": whole_deficit,
            "proper_subsets_checked": len(proper_deficits),
            "largest_proper_subset_deficit": max(proper_deficits),
            "minimum_nonempty_filling_cost": whole_deficit-max(proper_deficits)},
        "regional_capacity": {"defect_regions": len(regions),
            "connected_fast_hull_comparisons": connected_capacity_checks,
            "perimeter_identity_checks": boundary_identities,
            "supermodular_pair_checks": supermodular_checks,
            "disjoint_interface_checks": interface_checks,
            "separated_additivity_checks": additive_checks,
            "exterior_touching_defect_regions": exterior_capacity_checks,
            "exterior_perimeter_identity_checks": exterior_identity_checks,
            "nonzero_exterior_correction_checks": nonzero_exterior_terms,
            "maximum_integer_capacity": max(capacities)},
        "square_counts": counts,
        "acceptance_arithmetic": "integers and fractions.Fraction",
        "acceptance_remains_active_under_python_O": True,
        "elapsed_seconds": perf_counter()-started,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="Also write this JSON result")
    args = parser.parse_args()
    result = run_checks()
    text = json.dumps(result, indent=2) + "\n"
    if args.output is not None:
        args.output.write_text(text, encoding="utf-8")
    summary = {k: v for k, v in result.items() if k != "seed_results"}
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
