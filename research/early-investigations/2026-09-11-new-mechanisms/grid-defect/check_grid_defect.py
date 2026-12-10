#!/usr/bin/env python3
"""Exact finite algebra plus explicitly non-certifying sine-basis diagnostics.

Run from any directory with Python's standard library only:
    python3 -B path/to/check_grid_defect.py
The durable output is checks.json next to this script.
"""

from fractions import Fraction as Q
import json
import math
from pathlib import Path


def matmul(a, b):
    return [[sum((a[i][k] * b[k][j] for k in range(len(b))), Q(0))
             for j in range(len(b[0]))] for i in range(len(a))]


def transpose(a):
    return [list(row) for row in zip(*a)]


def trace(a):
    return sum((a[i][i] for i in range(len(a))), Q(0))


def rectangular_matrix(nx, ny):
    vertices = [(x, y) for x in range(nx) for y in range(ny)]
    return [[Q(4 if i == j else -1 if
               abs(x - xx) + abs(y - yy) == 1 else 0)
             for j, (xx, yy) in enumerate(vertices)]
            for i, (x, y) in enumerate(vertices)]


def outer(v):
    return [[x * y for y in v] for x in v]


def add(a, b):
    return [[x + y for x, y in zip(r, s)] for r, s in zip(a, b)]


def scale(a, t):
    return [[t * x for x in row] for row in a]


def encoded(a):
    if isinstance(a, Q):
        return str(a)
    if isinstance(a, list):
        return [encoded(x) for x in a]
    return a


def exact_partial_cut():
    h = rectangular_matrix(2, 2)
    ground = [Q(1, 2)] * 4
    # v=(1,0,0,-1)/sqrt(2) is a mixed eigenvector at eigenvalue 4.
    signed = [Q(1), Q(0), Q(0), Q(-1)]
    p = add(outer(ground), scale(outer(signed), Q(1, 2)))
    hp = matmul(h, p)
    assert matmul(p, p) == p
    assert transpose(p) == p
    assert matmul(h, p) == matmul(p, h)
    assert trace(p) == 2 and trace(hp) == 6
    assert [p[i][i] for i in range(4)] == [Q(3, 4), Q(1, 4), Q(1, 4), Q(3, 4)]
    # Exact eigenvectors establish the entire spectrum 2,4,4,6.
    modes = [[1, 1, 1, 1], [1, -1, 1, -1],
             [1, 1, -1, -1], [1, -1, -1, 1]]
    for v, eigenvalue in zip(modes, [2, 4, 4, 6]):
        assert [row[0] for row in matmul(h, [[Q(x)] for x in v])] == [eigenvalue * x for x in v]
    assert matmul(p, [[x] for x in ground]) == [[x] for x in ground]
    # Each of the four edge products is sqrt(3)/4, hence q(phi)=8-2sqrt(3).
    # J=2sqrt(3)-2 >=0 since 3>=1; J<2<14=7*tau since 3<4.
    # 8J^2=128-64sqrt(3)<128<784=49*m*E*tau.
    assert Q(3) >= 1 and Q(3) < 4 and 2 < 14 and 128 < 784
    return {"evidence": "exact rational projection and eigenvector checks; exact radical comparison",
            "H": encoded(h), "P": encoded(p), "spectrum": [2, 4, 4, 6],
            "m": 2, "E": 4, "tau": 2, "J": "2*sqrt(3)-2",
            "J_bound": "J < 2 < 7*tau = 14",
            "squared_bound": "8*J^2 < 128 < 49*m*E*tau = 784"}


def exact_component_mixing():
    block = rectangular_matrix(2, 2)
    h = [[Q(0) for _ in range(8)] for _ in range(8)]
    for shift in (0, 4):
        for i in range(4):
            for j in range(4):
                h[shift + i][shift + j] = block[i][j]
    a = [Q(1, 2)] * 4 + [Q(0)] * 4
    b = [Q(0)] * 4 + [Q(1, 2)] * 4
    w = [Q(x, 2) for x in (1, -1, 1, -1)] * 2
    p = add(add(outer(a), outer(b)), scale(outer(w), Q(1, 2)))
    assert matmul(p, p) == p and matmul(h, p) == matmul(p, h)
    assert trace(p) == 3 and trace(matmul(h, p)) == 8
    assert [p[i][i] for i in range(8)] == [Q(3, 8)] * 8
    assert sum((p[i][i] for i in range(4)), Q(0)) == Q(3, 2)
    # Both ground modes are included, and the added mixed mode has energy 4.
    for v, energy in ((a, 2), (b, 2), (w, 4)):
        assert matmul(h, [[x] for x in v]) == [[energy * x] for x in v]
        assert matmul(p, [[x] for x in v]) == [[x] for x in v]
    # Constant diagonal makes phi constant; H has row sums 2, so q(phi)=2m=6.
    mass, energy, energy_sum, density_energy = 3, 4, 8, 6
    deficit = mass * energy - energy_sum
    defect = energy_sum - density_energy
    assert defect == 2 and deficit == 4
    assert defect <= 7 * deficit and 8 * defect**2 <= 49 * mass * energy * deficit
    return {"evidence": "exact rational projection with cross-component mixing",
            "H": encoded(h), "P": encoded(p), "component_masses": ["3/2", "3/2"],
            "m": mass, "E": energy, "tau": deficit, "J": defect}


def checkerboard_exact(n):
    black = [(x, y) for x in range(2 * n) for y in range(2 * n) if (x + y) % 2 == 0]
    white = [(x, y) for x in range(2 * n) for y in range(2 * n) if (x + y) % 2 == 1]
    b = [[Q(int(abs(x - xx) + abs(y - yy) == 1)) for xx, yy in white] for x, y in black]
    bbt = matmul(b, transpose(b))
    edges = [(i, j, int(bbt[i][j])) for i in range(len(black)) for j in range(i) if bbt[i][j]]
    assert len(black) == 2 * n**2
    assert len(edges) == 8 * n**2 - 8 * n + 1
    # Exact Schur and lift-mass identities at e=1 (a=3).
    a = Q(3)
    schur = [[(a if i == j else 0) - bbt[i][j] / a for j in range(len(black))]
             for i in range(len(black))]
    mass = [[(Q(1) if i == j else 0) + bbt[i][j] / a**2 for j in range(len(black))]
            for i in range(len(black))]
    assert all(schur[i][j] < 0 for i, j, _ in edges)
    lift = [list(row) for row in [[Q(int(i == j)) for j in range(len(black))] for i in range(len(black))]]
    lift += scale(transpose(b), 1 / a)
    assert matmul(transpose(lift), lift) == mass
    bound_applies = len(black) >= 3
    return {"n": n, "black_vertices": len(black), "schur_edges": len(edges),
            "planar_edge_bound_applies": bound_applies,
            "planar_edge_bound": 3 * len(black) - 6 if bound_applies else None,
            "violates_planar_edge_bound": bound_applies and len(edges) > 3 * len(black) - 6,
            "black_coordinates": black, "edge_common_neighbor_counts": edges,
            "schur_energy": 1, "mass_identity_exact": True}


def sine_diagnostics():
    cases = 0
    max_contraction_error = 0.0
    for n in range(1, 257):
        theta = math.pi / (2 * (n + 1))
        eps = [4 * math.sin(k * theta)**2 for k in range(1, n + 1)]
        for k in range(1, n + 1):
            residual = eps[(k + 1) // 2 - 1] - eps[0] - (eps[k - 1] - eps[0]) / 2
            max_contraction_error = max(max_contraction_error, residual)
            assert residual < 2e-13
            cases += 1

    grid_cuts = 0
    max_linear_ratio = 0.0
    max_square_ratio = 0.0
    max_orthogonality_error = 0.0
    worst_linear = None
    worst_square = None
    for nx in range(1, 9):
        for ny in range(1, 9):
            coordinates = [(x, y) for x in range(1, nx + 1) for y in range(1, ny + 1)]
            count = nx * ny
            edges = [(i, j) for i, (x, y) in enumerate(coordinates)
                     for j, (xx, yy) in enumerate(coordinates[:i])
                     if abs(x - xx) + abs(y - yy) == 1]
            data = []
            for k in range(1, nx + 1):
                for l in range(1, ny + 1):
                    eigenvalue = 4 * (math.sin(math.pi * k / (2 * (nx + 1)))**2
                                      + math.sin(math.pi * l / (2 * (ny + 1)))**2)
                    vector = [2 / math.sqrt((nx + 1) * (ny + 1))
                              * math.sin(math.pi * k * x / (nx + 1))
                              * math.sin(math.pi * l * y / (ny + 1)) for x, y in coordinates]
                    data.append((eigenvalue, k, l, vector))
            data.sort(key=lambda z: (z[0], z[1], z[2]))
            for i, left in enumerate(data):
                for j, right in enumerate(data):
                    error = abs(sum(x * y for x, y in zip(left[3], right[3])) - int(i == j))
                    max_orthogonality_error = max(max_orthogonality_error, error)
            rho = [0.0] * count
            energy_sum = 0.0
            ground = data[0][0]
            for m, (energy, k, l, vector) in enumerate(data, 1):
                for i in range(count):
                    rho[i] += vector[i]**2
                energy_sum += energy
                phi = [math.sqrt(max(0, x)) for x in rho]
                density_energy = 4 * sum(rho) - 2 * sum(phi[i] * phi[j] for i, j in edges)
                deficit = m * energy - energy_sum
                defect = energy_sum - density_energy
                tolerance = 2e-10 * max(1, m * energy)
                assert defect >= -tolerance
                assert deficit >= m * (energy - ground) / 8 - tolerance
                assert defect <= 7 * deficit + tolerance
                assert 8 * defect**2 <= 49 * m * energy * deficit + tolerance
                if deficit > 1e-9:
                    linear_ratio = defect / deficit
                    square_ratio = defect**2 / (m * energy * deficit)
                    if linear_ratio > max_linear_ratio:
                        max_linear_ratio, worst_linear = linear_ratio, [nx, ny, m]
                    if square_ratio > max_square_ratio:
                        max_square_ratio, worst_square = square_ratio, [nx, ny, m]
                grid_cuts += 1
    return {"evidence": "floating-point diagnostics, not interval or proof certificates",
            "one_dimensional_lengths": [1, 256], "one_dimensional_cases": cases,
            "max_contraction_residual": max_contraction_error,
            "rectangular_side_counts": [1, 8], "all_initial_product_basis_cuts": grid_cuts,
            "max_orthogonality_error": max_orthogonality_error,
            "max_J_over_tau": max_linear_ratio, "max_J_over_tau_at_nx_ny_m": worst_linear,
            "proved_linear_constant": 7,
            "max_J_squared_over_mE_tau": max_square_ratio,
            "max_square_ratio_at_nx_ny_m": worst_square,
            "proved_square_constant": 49 / 8,
            "mesh_note": "Computed at h=1. Exact scaling H_h=h^-2 H_1 preserves both tested ratios."}


def main():
    output = {"status": "all requested checks passed",
              "exact_mixed_threshold_2x2": exact_partial_cut(),
              "exact_cross_component_mixing": exact_component_mixing(),
              "exact_checkerboard_counts": [checkerboard_exact(n) for n in range(1, 5)],
              "sine_basis_diagnostics": sine_diagnostics(),
              "scope": "Restricted-grid mathematics is proved in RESULT.md; these checks do not prove general grid G or Pólya."}
    path = Path(__file__).with_name("checks.json")
    path.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"status": output["status"], "retained_output": str(path),
                      "diagnostics": output["sine_basis_diagnostics"]}, indent=2))


if __name__ == "__main__":
    main()
