#!/usr/bin/env python3
"""Exact certificate for the equilateral CR interpolation constant 1/sqrt(27).

This is a one-time, 105-by-105 integer positive-definiteness check.  It is not
the full geometric enumeration needed to prove the universal 99% bound.
All acceptance conditions remain active under python -O.  Decimal values and
timing are diagnostic only; no floating-point value decides acceptance.

Run: python verify_cr_constant.py --output cr_constant_certificate.json
"""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from time import perf_counter
import json


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def constrained_integer_matrix():
    """Construct Q^T (3961 K - 216 D) Q in a deterministic edge ordering."""
    q = 8
    triangles = []
    for i in range(q):
        for j in range(q - i):
            triangles.append(((i, j), (i + 1, j), (i, j + 1)))
            if i + j + 2 <= q:
                triangles.append(
                    ((i + 1, j), (i + 1, j + 1), (i, j + 1))
                )
    require(len(triangles) == q * q, "wrong triangle count")

    edge_numbers = {}
    triangle_edges = []
    for triangle in triangles:
        row = []
        for a, b in ((0, 1), (1, 2), (2, 0)):
            edge = tuple(sorted((triangle[a], triangle[b])))
            if edge not in edge_numbers:
                edge_numbers[edge] = len(edge_numbers)
            row.append(edge_numbers[edge])
        triangle_edges.append(row)
    require(len(edge_numbers) == 108, "wrong edge count")

    side_groups = [[], [], []]
    for edge, number in edge_numbers.items():
        if all(point[0] == 0 for point in edge):
            side_groups[0].append(number)
        if all(point[1] == 0 for point in edge):
            side_groups[1].append(number)
        if all(sum(point) == q for point in edge):
            side_groups[2].append(number)
    require(all(len(group) == q for group in side_groups),
            "wrong boundary side edge count")
    require(len(set(sum(side_groups, []))) == 3 * q,
            "boundary side constraints overlap")

    eliminated = [group[-1] for group in side_groups]
    remaining = [e for e in range(len(edge_numbers)) if e not in eliminated]
    column = {edge: i for i, edge in enumerate(remaining)}
    q_rows = [{} for _ in edge_numbers]
    for edge, i in column.items():
        q_rows[edge] = {i: 1}
    for group, pivot in zip(side_groups, eliminated):
        q_rows[pivot] = {column[e]: -1 for e in group if e != pivot}

    n = len(remaining)
    require(n == 105, "wrong constrained dimension")
    matrix = [[0] * n for _ in range(n)]
    for edges in triangle_edges:
        for e in edges:
            for f in edges:
                coefficient = 2 * 3961 - 216 if e == f else -3961
                for i, x in q_rows[e].items():
                    for j, y in q_rows[f].items():
                        matrix[i][j] += coefficient * x * y
    require(all(matrix[i][j] == matrix[j][i]
                for i in range(n) for j in range(n)),
            "assembled matrix is not symmetric")
    return matrix


def positive_leading_minors(matrix):
    """Symmetric fraction-free Bareiss elimination; return all leading minors."""
    matrix = [row[:] for row in matrix]
    n = len(matrix)
    previous = 1
    minors = []
    for k in range(n):
        pivot = matrix[k][k]
        require(pivot > 0, f"nonpositive leading minor of order {k + 1}")
        minors.append(pivot)
        for i in range(k + 1, n):
            for j in range(i, n):
                numerator = (
                    pivot * matrix[i][j] - matrix[i][k] * matrix[j][k]
                )
                value, remainder = divmod(numerator, previous)
                require(remainder == 0,
                        f"inexact Bareiss division at {(k, i, j)}")
                matrix[i][j] = matrix[j][i] = value
        for i in range(k + 1, n):
            matrix[i][k] = matrix[k][i] = 0
        previous = pivot
    return minors


def verify():
    started = perf_counter()
    F = Fraction
    # Machin's identity and alternating arctangent bounds give pi > pi_lower.
    pi_lower = 16 * (F(1, 5) - F(1, 3 * 5**3)) - 4 * F(1, 239)
    require(pi_lower > F(157, 50), "failed elementary pi lower bound")
    require(F(9, 16) / pi_lower**2 + F(1, 48) < F(5, 64),
            "failed analytic bootstrap interpolation bound")
    require(1 - F(27 * 5, 64 * 8**2) == F(3961, 4096),
            "wrong bootstrap denominator")
    require((F(27) / F(3961, 4096)) / (8 * 8**2) == F(216, 3961),
            "wrong integer matrix spectral threshold")

    matrix = constrained_integer_matrix()
    encoded = json.dumps(matrix, separators=(",", ":")).encode("ascii")
    matrix_hash = sha256(encoded).hexdigest()
    minors = positive_leading_minors(matrix)
    require(len(minors) == 105, "incomplete positive-definiteness certificate")
    elapsed = perf_counter() - started
    return {
        "certificate": "equilateral_cr_interpolation_squared_constant_1_over_27",
        "accepted": True,
        "acceptance_arithmetic": "exact integers and rational numbers",
        "mesh_subdivisions_per_original_edge": 8,
        "small_triangles": 64,
        "edge_degrees_before_constraints": 108,
        "independent_original_side_mean_constraints": 3,
        "matrix_dimension": 105,
        "matrix_definition": "Q^T (3961 K - 216 D) Q",
        "matrix_sha256": matrix_hash,
        "all_leading_principal_minors_positive": True,
        "minimum_leading_principal_minor": str(min(minors)),
        "determinant_decimal_digits": len(str(minors[-1])),
        "leading_principal_minors": [str(value) for value in minors],
        "elapsed_seconds_diagnostic_only": elapsed,
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", help="write the complete JSON certificate")
    args = parser.parse_args()
    result = verify()
    if args.output:
        with open(args.output, "w", encoding="utf-8") as handle:
            json.dump(result, handle, indent=2)
            handle.write("\n")
    summary = {key: value for key, value in result.items()
               if key != "leading_principal_minors"}
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
