#!/usr/bin/env python3
"""Independent exact checks of the cached-edge inertia formula.

This checks all 64 subsets of six removable adjacency edges in a finite
honeycomb patch. It compares the cached small-matrix formula with fresh
dual matrices and independently assembled CR edge matrices. This is an
implementation check of the algebraic reduction, not a universal mask
enumeration or a cluster runtime benchmark. Only the Python standard
library is required, and all acceptance comparisons are exact.
"""

from fractions import Fraction as F
from itertools import combinations
import json
from time import perf_counter


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def factor_ldl(matrix):
    """Exact fixed-order LDL^T; its domain here has no zero principal minors."""
    n = len(matrix)
    work = [[F(x) for x in row] for row in matrix]
    lower = [[F(i == j) for j in range(n)] for i in range(n)]
    diagonal = []
    for k in range(n):
        pivot = work[k][k]
        require(pivot != 0, "unexpected zero pivot")
        diagonal.append(pivot)
        for i in range(k + 1, n):
            lower[i][k] = work[i][k] / pivot
        for i in range(k + 1, n):
            for j in range(i, n):
                work[j][i] -= lower[i][k] * pivot * lower[j][k]
                work[i][j] = work[j][i]
    return lower, diagonal


def negative_count(matrix):
    return sum(pivot < 0 for pivot in factor_ldl(matrix)[1])


def solve_ldl(lower, diagonal, rhs):
    n = len(diagonal)
    y = [F(0)] * n
    for i in range(n):
        y[i] = F(rhs[i]) - sum(lower[i][j] * y[j] for j in range(i))
    z = [y[i] / diagonal[i] for i in range(n)]
    x = [F(0)] * n
    for i in range(n - 1, -1, -1):
        x[i] = z[i] - sum(lower[j][i] * x[j] for j in range(i + 1, n))
    return x


def honeycomb_patch(side):
    vertices = [(color, i, j) for color in (0, 1)
                for i in range(side) for j in range(side)]
    index = {vertex: i for i, vertex in enumerate(vertices)}
    edges = []
    for i in range(side):
        for j in range(side):
            up = index[(0, i, j)]
            for di, dj in ((i, j), (i - 1, j), (i, j - 1)):
                if 0 <= di < side and 0 <= dj < side:
                    edges.append((up, index[(1, di, dj)]))
    return vertices, index, edges


def dual_matrix(n, edges, epsilon):
    matrix = [[F(6) - epsilon if i == j else F(0)
               for j in range(n)] for i in range(n)]
    for i, j in edges:
        matrix[i][i] -= 1
        matrix[j][j] -= 1
        matrix[i][j] -= 1
        matrix[j][i] -= 1
    return matrix


def cr_edge_matrix(edges, epsilon):
    """Assemble 6I-B^T B-epsilon I directly from the remaining edge list."""
    return [[F(6) - epsilon - len(set(left) & set(right)) if i == j
             else -F(len(set(left) & set(right)))
             for j, right in enumerate(edges)] for i, left in enumerate(edges)]


def all_principal_inertias(matrix):
    """Binary inclusion/Schur traversal, sharing work across all subsets."""
    counts = {}
    entry_updates = 0

    def visit(current, offset, selected, negative):
        nonlocal entry_updates
        n = len(current)
        if n == 0:
            counts[selected] = negative
            return
        remaining = [row[1:] for row in current[1:]]
        visit(remaining, offset + 1, selected, negative)
        pivot = current[0][0]
        require(pivot != 0, "unexpected zero principal-Schur pivot")
        schur = [row[:] for row in remaining]
        for i in range(n - 1):
            for j in range(i, n - 1):
                schur[i][j] -= current[i + 1][0] * current[0][j + 1] / pivot
                schur[j][i] = schur[i][j]
                entry_updates += 1
        visit(schur, offset + 1, selected | (1 << offset),
              negative + (pivot < 0))

    visit(matrix, 0, 0, 0)
    return counts, entry_updates


def main():
    started = perf_counter()
    vertices, index, edges = honeycomb_patch(3)
    n = len(vertices)
    epsilon = F(5, 4)
    require(0 < epsilon < 3 and epsilon.denominator > 1,
            "the exact no-pivot theorem requires rational noninteger epsilon")
    selected_up = {index[(0, 1, 1)], index[(0, 2, 2)]}
    removable = [edge for edge in edges if edge[0] in selected_up]
    require(len(removable) == 6, "wrong uncertain-edge count")
    reference = dual_matrix(n, edges, epsilon)
    lower, diagonal = factor_ldl(reference)
    reference_count = sum(x < 0 for x in diagonal)
    solutions = []
    for i, j in removable:
        rhs = [F(0)] * n
        rhs[i] = rhs[j] = F(1)
        solutions.append(solve_ldl(lower, diagonal, rhs))
    cache = [[F(a == b) + solutions[b][i] + solutions[b][j]
              for b in range(len(removable))]
             for a, (i, j) in enumerate(removable)]
    require(all(cache[i][j] == cache[j][i]
                for i in range(len(cache)) for j in range(len(cache))),
            "cached correction is not symmetric")

    # Independently build the same cache through the one-color Schur matrix.
    up = [i for i, vertex in enumerate(vertices) if vertex[0] == 0]
    down = [i for i, vertex in enumerate(vertices) if vertex[0] == 1]
    diagonal_up = [reference[i][i] for i in up]
    adjacency = [[-reference[i][j] for j in down] for i in up]
    scalar = [[reference[i][j] - sum(
        adjacency[k][ii] * adjacency[k][jj] / diagonal_up[k]
        for k in range(len(up)))
        for jj, j in enumerate(down)] for ii, i in enumerate(down)]
    scalar_lower, scalar_diagonal = factor_ldl(scalar)
    require(sum(x < 0 for x in scalar_diagonal) == reference_count,
            "one-color scalar and reference inertias disagree")
    transformed = []
    for edge_up, edge_down in removable:
        k = up.index(edge_up)
        transformed.append([F(j == edge_down) + adjacency[k][jj] / diagonal_up[k]
                            for jj, j in enumerate(down)])
    scalar_solutions = [solve_ldl(scalar_lower, scalar_diagonal, column)
                        for column in transformed]
    for a, edge_a in enumerate(removable):
        for b, edge_b in enumerate(removable):
            correction = (F(1) / reference[edge_a[0]][edge_a[0]]
                          if edge_a[0] == edge_b[0] else F(0))
            scalar_cache = F(a == b) + correction + sum(
                left * right for left, right in zip(transformed[a], scalar_solutions[b]))
            require(cache[a][b] == scalar_cache,
                    "dual and one-color scalar caches disagree")
    recursive_counts, recursive_updates = all_principal_inertias(cache)
    require(len(recursive_counts) == 1 << len(removable),
            "recursive subset traversal did not cover every subset")
    counts = {}
    checks = 0
    for mask in range(1 << len(removable)):
        subset = [i for i in range(len(removable)) if mask & (1 << i)]
        removed_edges = {removable[i] for i in subset}
        remaining = [edge for edge in edges if edge not in removed_edges]
        small = [[cache[i][j] for j in subset] for i in subset]
        predicted = reference_count - negative_count(small)
        actual_dual = negative_count(dual_matrix(n, remaining, epsilon))
        actual_cr = negative_count(cr_edge_matrix(remaining, epsilon))
        require(predicted == actual_dual == actual_cr,
                "cached, dual, and CR inertias disagree")
        require(predicted == reference_count - recursive_counts[mask],
                "recursive shared-Schur inertia disagrees")
        counts[actual_dual] = counts.get(actual_dual, 0) + 1
        checks += 1
    all_negative = negative_count(cache)
    for size in range(len(removable) + 1):
        lower_bound = max(0, all_negative - len(removable) + size)
        for subset in combinations(range(len(removable)), size):
            small = [[cache[i][j] for j in subset] for i in subset]
            require(negative_count(small) >= lower_bound,
                    "principal-submatrix cardinality bound failed")
    print(json.dumps({
        "scope": "Exact finite checks of edge-family inertia identities",
        "triangles": n, "reference_edges": len(edges),
        "uncertain_edges": len(removable), "epsilon": str(epsilon),
        "reference_negative_count": reference_count,
        "subsets_checked": checks,
        "negative_count_histogram": counts,
        "cache_dimension": len(cache),
        "methods_compared": ["cached correction", "fresh dual LDL", "fresh CR edge LDL",
                             "recursive shared-Schur traversal", "scalar-factor cache"],
        "recursive_symmetric_entry_updates": recursive_updates,
        "acceptance_arithmetic": "fractions.Fraction",
        "elapsed_seconds": perf_counter() - started,
    }, indent=2))


if __name__ == "__main__":
    main()
