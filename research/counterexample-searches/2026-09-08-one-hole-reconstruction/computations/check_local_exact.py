#!/usr/bin/env python3
"""Independent exact checks of Note 28 P2 local matrices and candidate area.

Run with Python 3; no third-party packages. Prints JSON; writes no files.
Polynomials are reconstructed in the reference variables x=lambda_1,
y=lambda_2, lambda_0=1-x-y, independently of the stated matrix entries.
All integrations, comparisons, and LDL pivots use fractions.Fraction.
These local algebraic checks do not certify computed Bloch eigenvalues.
"""

from fractions import Fraction as F
from math import factorial
import json


def add(*polys):
    out = {}
    for p in polys:
        for key, value in p.items():
            out[key] = out.get(key, F(0)) + value
    return {key: value for key, value in out.items() if value}


def scale(p, c):
    return {key: c * value for key, value in p.items() if c * value}


def mul(p, q):
    out = {}
    for (i, j), a in p.items():
        for (k, l), b in q.items():
            key = (i + k, j + l)
            out[key] = out.get(key, F(0)) + a * b
    return {key: value for key, value in out.items() if value}


def deriv(p, axis):
    out = {}
    for powers, value in p.items():
        if powers[axis]:
            new = list(powers)
            new[axis] -= 1
            out[tuple(new)] = value * powers[axis]
    return out


def integral(p, area):
    return sum((value * 2 * area * F(factorial(i) * factorial(j),
                                    factorial(i + j + 2))
                for (i, j), value in p.items()), F(0))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def det(a, b):
    return a[0] * b[1] - a[1] * b[0]


def triangle_data(vertices):
    a, b = sub(vertices[1], vertices[0]), sub(vertices[2], vertices[0])
    jac = det(a, b)
    assert jac != 0
    g1 = (b[1] / jac, -b[0] / jac)
    g2 = (-a[1] / jac, a[0] / jac)
    g0 = tuple(-x - y for x, y in zip(g1, g2))
    return abs(jac) / 2, (g0, g1, g2)


LAM = ({(0, 0): F(1), (1, 0): F(-1), (0, 1): F(-1)},
       {(1, 0): F(1)}, {(0, 1): F(1)})
EDGES = ((0, 1), (1, 2), (2, 0))
SHAPES = [add(scale(mul(p, p), 2), scale(p, -1)) for p in LAM]
SHAPES += [scale(mul(LAM[i], LAM[j]), 4) for i, j in EDGES]
assert add(*SHAPES) == {(0, 0): F(1)}


def integrated_matrices(vertices):
    area, gradients = triangle_data(vertices)
    derivs = [[deriv(p, axis) for axis in (0, 1)] for p in SHAPES]
    physical = [[add(scale(px, gradients[1][axis]),
                     scale(py, gradients[2][axis])) for axis in (0, 1)]
                for px, py in derivs]
    mass = [[integral(mul(p, q), area) for q in SHAPES] for p in SHAPES]
    stiff = [[integral(add(mul(dp[0], dq[0]), mul(dp[1], dq[1])), area)
              for dq in physical] for dp in physical]
    return mass, stiff


def note28_matrices(vertices):
    area, grad = triangle_data(vertices)
    gram = [[sum(x * y for x, y in zip(a, b)) for b in grad] for a in grad]
    table = ((6, -1, -1, 0, -4, 0), (-1, 6, -1, 0, 0, -4),
             (-1, -1, 6, -4, 0, 0), (0, 0, -4, 32, 16, 16),
             (-4, 0, 0, 16, 32, 16), (0, -4, 0, 16, 16, 32))
    mass = [[area * F(x, 180) for x in row] for row in table]
    stiff = [[F(0) for _ in range(6)] for _ in range(6)]
    for i in range(3):
        for j in range(3):
            stiff[i][j] = area * gram[i][j] * (1 if i == j else F(-1, 3))
        for e, edge in enumerate(EDGES, 3):
            if i in edge:
                j = next(v for v in edge if v != i)
                stiff[i][e] = stiff[e][i] = F(4, 3) * area * gram[i][j]
    for e, edge in enumerate(EDGES, 3):
        for f, other in enumerate(EDGES, 3):
            if e == f:
                stiff[e][f] = F(4, 3) * area * sum(gram[i][i] for i in range(3))
            else:
                i = next(v for v in edge if v not in other)
                k = next(v for v in other if v not in edge)
                stiff[e][f] = F(8, 3) * area * gram[i][k]
    return mass, stiff


def positive_ldl_pivots(matrix):
    n = len(matrix)
    lower = [[F(i == j) for j in range(n)] for i in range(n)]
    diag = []
    for j in range(n):
        pivot = matrix[j][j] - sum(lower[j][k] ** 2 * diag[k] for k in range(j))
        assert pivot > 0, (j, pivot)
        diag.append(pivot)
        for i in range(j + 1, n):
            lower[i][j] = (matrix[i][j] - sum(lower[i][k] * lower[j][k] * diag[k]
                                            for k in range(j))) / pivot
    for i in range(n):
        for j in range(n):
            assert matrix[i][j] == sum(lower[i][k] * diag[k] * lower[j][k]
                                      for k in range(n))
    return [str(x) for x in diag]


def as_point(x, y):
    return F(x), F(y)


def main():
    h, t = F(7, 4), F(7, 50)
    v0, v1, v2 = as_point(0, 0), as_point(2, 0), as_point(1, h)
    verts = (v0, v1, v2)
    centroid = tuple(sum(v[j] for v in verts) / 3 for j in (0, 1))
    midpoints = [tuple((verts[i][j] + verts[(i + 1) % 3][j]) / 2 for j in (0, 1))
                 for i in range(3)]
    hole = [tuple(centroid[j] + t * (m[j] - centroid[j]) for j in (0, 1))
            for m in midpoints]
    material_triangles = []
    for i in range(3):
        material_triangles.extend(((verts[i], midpoints[i], hole[i]),
                                   (verts[i], hole[i], hole[i - 1]),
                                   (verts[i], hole[i - 1], midpoints[i - 1])))
    filled = (v1, as_point(3, h), v2)
    material_triangles.append(filled)
    material_area = sum(triangle_data(tri)[0] for tri in material_triangles)
    hole_area = triangle_data(hole)[0]
    assert hole_area == h * t ** 2 / 4 == F(343, 40000)
    assert material_area == 2 * h - h * t ** 2 / 4 == F(139657, 40000)

    tests = [("reference", (as_point(0, 0), as_point(1, 0), as_point(0, 1))),
             ("rational_oblique", (as_point(F(-1, 3), F(2, 7)),
                                    as_point(F(5, 4), F(-1, 9)),
                                    as_point(F(3, 8), F(7, 5))))]
    tests += [("candidate_piece_%02d" % i, tri) for i, tri in enumerate(material_triangles)]
    checks = []
    for name, vertices in tests:
        for orientation, tri in (("forward", vertices), ("reverse", tuple(reversed(vertices)))):
            mass, stiff = integrated_matrices(tri)
            stated_mass, stated_stiff = note28_matrices(tri)
            assert mass == stated_mass
            assert stiff == stated_stiff
            area, _ = triangle_data(tri)
            assert [sum(row) for row in stiff] == [F(0)] * 6
            assert [sum(row) for row in mass] == [F(0)] * 3 + [area / 3] * 3
            assert sum(map(sum, mass)) == area
            mass_pivots = positive_ldl_pivots(mass)
            fixed_pivots = positive_ldl_pivots([row[1:] for row in stiff[1:]])
            checks.append({"name": name, "orientation": orientation, "area": str(area),
                           "mass_ldl_positive_pivots": mass_pivots,
                           "stiffness_vertex_0_fixed_ldl_positive_pivots": fixed_pivots})
    print(json.dumps({
        "status": "all_exact_checks_passed",
        "arithmetic": "fractions.Fraction throughout; exact reference-polynomial integration",
        "number_of_triangles_including_orientation_reversal": len(checks),
        "entries_compared_per_matrix": 36,
        "partition_of_unity": "exact polynomial identity",
        "mass_row_sums": "(0,0,0,A/3,A/3,A/3)",
        "stiffness_row_sums": "all zero",
        "candidate": {"h": str(h), "t_plus": str(t), "t_minus": "0",
                      "hole_vertices": [[str(x) for x in p] for p in hole],
                      "hole_area": str(hole_area), "material_area": str(material_area),
                      "material_area_decimal": float(material_area)},
        "free_bloch_spectrum": {
            "convention": "u(x+B*k)=exp(i*theta.dot(k))*u(x)",
            "B": "[[2,1],[0,h]]",
            "q": "(theta_1/2, (theta_2-theta_1/2)/h)",
            "eigenvalues": "((theta_1+2*pi*m)/2)^2 + ((theta_2+2*pi*n-(theta_1+2*pi*m)/2)/h)^2, (m,n) in Z^2",
            "integrated_free_count_per_cell": "(2*h)*E/(4*pi)",
            "status": "analytic plane-wave formula; no numerical spectral test in this script"},
        "checks": checks,
        "scope": "Exact local algebra and geometric area only; does not certify global assembly, floating eigenvalues, phase quadrature, or Polya."
    }, indent=2))


if __name__ == "__main__":
    main()
