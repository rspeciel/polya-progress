#!/usr/bin/env python3
"""Exact certificates for cycle006; standard-library rational arithmetic only.

Run from the project root:
    python3 -B campaign/investigations/006-new-route/check_exact.py
This prints JSON; the saved receipt is exact_receipt.json in this directory.
No numerical eigensolver or claimed continuum certificate is involved.
"""

from fractions import Fraction as F
import json


def assemble(side, h):
    """Assemble triangle integrals before restricting to Dirichlet vertices."""
    vertices = [(x, y) for y in range(h, side, h)
                for x in range(h, side, h)]
    index = {v: i for i, v in enumerate(vertices)}
    n = len(vertices)
    stiffness = [[F(0) for _ in range(n)] for _ in range(n)]
    mass = [[F(0) for _ in range(n)] for _ in range(n)]
    for y in range(0, side, h):
        for x in range(0, side, h):
            sw, se = (x, y), (x+h, y)
            ne, nw = (x+h, y+h), (x, y+h)
            for triangle in ((sw, se, ne), (sw, ne, nw)):
                a, b, c = triangle
                determinant = ((b[0]-a[0])*(c[1]-a[1])
                               - (b[1]-a[1])*(c[0]-a[0]))
                area = F(abs(determinant), 2)
                gradients = [
                    (F(b[1]-c[1], determinant), F(c[0]-b[0], determinant)),
                    (F(c[1]-a[1], determinant), F(a[0]-c[0], determinant)),
                    (F(a[1]-b[1], determinant), F(b[0]-a[0], determinant)),
                ]
                for i, vi in enumerate(triangle):
                    if vi not in index:
                        continue
                    for j, vj in enumerate(triangle):
                        if vj not in index:
                            continue
                        row, col = index[vi], index[vj]
                        stiffness[row][col] += area * sum(
                            gradients[i][p]*gradients[j][p] for p in (0, 1))
                        mass[row][col] += area * F(2 if i == j else 1, 12)
    return vertices, stiffness, mass


def pencil(stiffness, mass, energy):
    return [[x-energy*y for x, y in zip(kr, mr)]
            for kr, mr in zip(stiffness, mass)]


def ldl(matrix):
    n = len(matrix)
    lower = [[F(i == j) for j in range(n)] for i in range(n)]
    diagonal = []
    for i in range(n):
        pivot = matrix[i][i]-sum(lower[i][j]**2*diagonal[j] for j in range(i))
        assert pivot != 0
        diagonal.append(pivot)
        for k in range(i+1, n):
            lower[k][i] = (matrix[k][i]-sum(
                lower[k][j]*lower[i][j]*diagonal[j] for j in range(i)))/pivot
    reconstructed = [[sum(lower[i][k]*diagonal[k]*lower[j][k]
                          for k in range(n)) for j in range(n)] for i in range(n)]
    assert reconstructed == matrix
    return lower, diagonal


def convert(value):
    if isinstance(value, F):
        return str(value)
    if isinstance(value, dict):
        return {k: convert(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [convert(v) for v in value]
    return value


def main():
    vertices, stiffness, mass = assemble(4, 1)
    # Check the quoted full interior stencil against the triangle assembly.
    for i, vi in enumerate(vertices):
        for j, vj in enumerate(vertices):
            dx, dy = vi[0]-vj[0], vi[1]-vj[1]
            cardinal = abs(dx)+abs(dy) == 1
            diagonal_edge = (dx, dy) in ((1, 1), (-1, -1))
            assert stiffness[i][j] == (4 if i == j else -1 if cardinal else 0)
            assert mass[i][j] == (F(1, 2) if i == j else
                                  F(1, 12) if cardinal or diagonal_edge else 0)
    energy = F(7, 4)
    fine = pencil(stiffness, mass, energy)
    center = vertices.index((2, 2))
    permutation = [i for i in range(len(vertices)) if i != center]+[center]
    ordered = [[fine[i][j] for j in permutation] for i in permutation]
    lower, pivots = ldl(ordered)
    assert all(x > 0 for x in pivots[:-1])
    assert pivots[-1] == F(-40361, 30600)
    assert sum(map(sum, stiffness)) == 12
    assert sum(map(sum, mass)) == F(43, 6)
    assert sum(map(sum, fine)) == F(-13, 24)
    coarse_vertices, coarse_k, coarse_m = assemble(4, 2)
    coarse = pencil(coarse_k, coarse_m, energy)
    assert coarse_vertices == [(2, 2)]
    assert coarse_k == [[F(4)]] and coarse_m == [[F(2)]]
    assert coarse == [[F(1, 2)]]

    # The four exact cosine triples for (pi/3,0), (4pi/3,0),
    # (pi/3,pi), and (4pi/3,pi).
    cosines = [(F(1, 2), F(1), F(1, 2)),
               (F(-1, 2), F(1), F(-1, 2)),
               (F(1, 2), F(-1), F(-1, 2)),
               (F(-1, 2), F(-1), F(1, 2))]
    bloch_k = [4-2*s-2*t for s, t, st in cosines]
    bloch_m = [F(1, 2)+(s+t+st)/6 for s, t, st in cosines]
    bloch_lambda = [k/m for k, m in zip(bloch_k, bloch_m)]
    bloch_q = [k-F(5, 4)*m for k, m in zip(bloch_k, bloch_m)]
    assert bloch_lambda == [F(6, 5), F(6), F(15), F(21)]
    assert bloch_q == [F(-1, 24), F(19, 8), F(55, 12), F(79, 12)]
    bloch_positive_margin = min(bloch_q[1:])-3*abs(bloch_q[0])
    assert bloch_positive_margin == F(9, 4)
    bloch_schur = 4/sum(1/q for q in bloch_q)
    assert bloch_schur == F(-82555, 479002)

    activation_vertices, activation_k, activation_m = assemble(2, 1)
    assert activation_vertices == [(1, 1)]
    assert activation_k == [[F(4)]] and activation_m == [[F(1, 2)]]

    print(json.dumps(convert({
        "claim": "Unchanged-coarse-P1 dyadic inertia closure is false; no Polya counterexample",
        "arithmetic": "fractions.Fraction, exact triangle integration and reconstructed LDL",
        "finite_square": {
            "domain_side": 4, "domain_area": 16, "fine_spacing": 1,
            "coarse_spacing": 2, "physical_energy": energy,
            "vertex_order": vertices, "stiffness": stiffness, "mass": mass,
            "elimination_order": [vertices[i] for i in permutation],
            "ordered_pencil": ordered, "ldl_lower": lower, "ldl_diagonal": pivots,
            "eliminated_positive_pivots": pivots[:-1], "retained_schur": pivots[-1],
            "fine_negative_inertia": 1, "fine_nullity": 0,
            "ones_stiffness": sum(map(sum, stiffness)),
            "ones_mass": sum(map(sum, mass)), "ones_pencil": sum(map(sum, fine)),
            "coarse_stiffness": coarse_k, "coarse_mass": coarse_m,
            "coarse_pencil": coarse, "coarse_negative_inertia": 0,
        },
        "bloch_cell": {
            "coarse_phase": ["2*pi/3", "0"], "physical_energy": F(5, 4),
            "fine_stiffness_eigenvalues": bloch_k,
            "fine_mass_eigenvalues": bloch_m,
            "fine_generalized_eigenvalues": bloch_lambda,
            "fine_pencil_eigenvalues": bloch_q,
            "eliminated_positivity_margin": bloch_positive_margin,
            "retained_schur": bloch_schur,
            "coarse_normalized_generalized_eigenvalue": F(6),
            "coarse_normalized_energy": F(5), "coarse_pencil": F(1, 2),
        },
        "activation": {
            "initial_cells": [[0, 0], [1, 0], [0, 1]],
            "initial_interior_dofs": 0, "added_cell": [1, 1],
            "final_area": 4, "final_stiffness": activation_k,
            "final_mass": activation_m, "final_generalized_eigenvalue": F(8),
        },
    }), indent=2))


if __name__ == "__main__":
    main()
