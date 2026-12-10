#!/usr/bin/env python3
"""One small exact benchmark of shared principal-submatrix inertia work.

This compares two ways to count all principal submatrices of one cached
12-edge correction matrix. It records setup separately and reports the
largest numerator/denominator bit lengths observed in stored rational
matrix entries and pivots. It is not a full-mask or cluster benchmark.
Only the Python standard library is required.
"""

from fractions import Fraction as F
import json
import platform
import sys
from time import perf_counter

sys.dont_write_bytecode = True
from check_edge_updates import (dual_matrix, factor_ldl, honeycomb_patch,
                                require, solve_ldl)


class Bits:
    def __init__(self):
        self.numerator = 0
        self.denominator = 0

    def observe(self, value):
        value = F(value)
        self.numerator = max(self.numerator, abs(value.numerator).bit_length())
        self.denominator = max(self.denominator, value.denominator.bit_length())
        return value

    def matrix(self, matrix):
        for row in matrix:
            for value in row:
                self.observe(value)

    def report(self):
        return {"max_stored_numerator_bits": self.numerator,
                "max_stored_denominator_bits": self.denominator}


def fresh_negative_count(matrix, bits):
    """Fixed-order exact LDL, recording each stored Schur entry and pivot."""
    work = [[F(value) for value in row] for row in matrix]
    bits.matrix(work)
    negative = 0
    for k in range(len(work)):
        pivot = bits.observe(work[k][k])
        require(pivot != 0, "unexpected zero pivot")
        negative += pivot < 0
        multipliers = [bits.observe(work[i][k] / pivot)
                       for i in range(k + 1, len(work))]
        for ii, i in enumerate(range(k + 1, len(work))):
            for jj in range(ii, len(multipliers)):
                j = k + 1 + jj
                work[i][j] = bits.observe(
                    work[i][j] - multipliers[ii] * pivot * multipliers[jj])
                work[j][i] = work[i][j]
    return negative


def shared_counts(matrix, bits):
    counts = {}
    entry_updates = 0
    bits.matrix(matrix)

    def visit(current, index, selected, negative):
        nonlocal entry_updates
        size = len(current)
        if size == 0:
            counts[selected] = negative
            return
        remaining = [row[1:] for row in current[1:]]
        visit(remaining, index + 1, selected, negative)
        pivot = bits.observe(current[0][0])
        require(pivot != 0, "unexpected zero branch pivot")
        # Form the multipliers once, just as in the fresh LDL kernel.
        multipliers = [bits.observe(current[i][0] / pivot)
                       for i in range(1, size)]
        schur = [row[:] for row in remaining]
        for i in range(size - 1):
            for j in range(i, size - 1):
                schur[i][j] = bits.observe(
                    schur[i][j] - multipliers[i] * pivot * multipliers[j])
                schur[j][i] = schur[i][j]
                entry_updates += 1
        visit(schur, index + 1, selected | (1 << index),
              negative + (pivot < 0))

    visit(matrix, 0, 0, 0)
    return counts, entry_updates


def main():
    total_start = perf_counter()
    vertices, index, edges = honeycomb_patch(4)
    epsilon = F(5, 4)
    selected_up = {index[(0, i, j)] for i in (1, 2) for j in (1, 2)}
    removable = [edge for edge in edges if edge[0] in selected_up]
    require(len(removable) == 12, "expected exactly twelve candidate edges")
    reference = dual_matrix(len(vertices), edges, epsilon)
    started = perf_counter()
    lower, diagonal = factor_ldl(reference)
    factor_seconds = perf_counter() - started
    reference_count = sum(pivot < 0 for pivot in diagonal)
    started = perf_counter()
    solutions = []
    for i, j in removable:
        rhs = [F(0)] * len(vertices)
        rhs[i] = rhs[j] = F(1)
        solutions.append(solve_ldl(lower, diagonal, rhs))
    cache = [[F(a == b) + solutions[b][i] + solutions[b][j]
              for b in range(len(removable))]
             for a, (i, j) in enumerate(removable)]
    cache_seconds = perf_counter() - started
    require(all(cache[i][j] == cache[j][i]
                for i in range(len(cache)) for j in range(len(cache))),
            "cache is not symmetric")
    setup_bits = Bits()
    for matrix in (lower, [diagonal], solutions, cache):
        setup_bits.matrix(matrix)

    shared_bits = Bits()
    started = perf_counter()
    counts, entry_updates = shared_counts(cache, shared_bits)
    shared_seconds = perf_counter() - started
    require(len(counts) == 1 << len(removable), "incomplete shared traversal")

    fresh_bits = Bits()
    histogram = {}
    started = perf_counter()
    for mask in range(1 << len(removable)):
        selected = [i for i in range(len(removable)) if mask & (1 << i)]
        principal = [[cache[i][j] for j in selected] for i in selected]
        fresh = fresh_negative_count(principal, fresh_bits)
        require(fresh == counts[mask], "shared and fresh inertias disagree")
        domain_count = reference_count - fresh
        histogram[domain_count] = histogram.get(domain_count, 0) + 1
    fresh_seconds = perf_counter() - started
    print(json.dumps({
        "scope": "One small exact cached-principal-inertia benchmark; not a cluster forecast",
        "python_version": platform.python_version(),
        "platform": platform.platform(),
        "triangles": len(vertices), "reference_edges": len(edges),
        "uncertain_edges": len(removable), "epsilon": str(epsilon),
        "reference_negative_count": reference_count,
        "subsets_checked": len(counts), "domain_count_histogram": histogram,
        "reference_factor_seconds": factor_seconds,
        "cache_solves_and_assembly_seconds": cache_seconds,
        "shared_traversal_seconds": shared_seconds,
        "fresh_principal_ldl_seconds": fresh_seconds,
        "fresh_over_shared_time_ratio": fresh_seconds / shared_seconds,
        "shared_symmetric_entry_updates": entry_updates,
        "setup_stored_rational_bits": setup_bits.report(),
        "shared_stored_rational_bits": shared_bits.report(),
        "fresh_stored_rational_bits": fresh_bits.report(),
        "bit_observation_scope": "stored factor/cache/Schur entries and pivots; not temporary big integers",
        "timing_scope": "single runs including bit-observation instrumentation",
        "acceptance_arithmetic": "fractions.Fraction",
        "total_elapsed_seconds": perf_counter() - total_start,
    }, indent=2))


if __name__ == "__main__":
    main()
