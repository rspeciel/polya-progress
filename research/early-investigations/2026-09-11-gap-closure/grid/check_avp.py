#!/usr/bin/env python3
"""Exact frame checks and nonvalidated actual-grid spectral diagnostics.

Only the Python standard library is used. Run this script with python3 -B;
it writes checks.json beside itself. The universal proof is in RESULT.md.
"""

from fractions import Fraction as Q
import json
import math
from pathlib import Path


def exact_frame_check():
    # Torus characters at {0,pi}^2 separate these three lattice vertices.
    points = [(0, 0), (1, 0), (0, 1)]
    phi = [Q(1), Q(2), Q(3)]
    u = [Q(2, 3), Q(-4, 5), Q(7, 11)]
    average = Q(0)
    for p in [(0, 0), (1, 0), (0, 1), (1, 1)]:
        inner = sum((a*b*(-1)**(p[0]*x+p[1]*y)
                     for (x, y), a, b in zip(points, phi, u)), Q(0))
        average += inner**2 / 4
    diagonal = sum((a*a*b*b for a, b in zip(phi, u)), Q(0))
    assert average == diagonal
    # Exact coefficient accounting for continuum/grid constants.
    assert Q(8) * Q(1, 4) == 2
    assert Q(8) * Q(1, 16) == Q(1, 2)
    return {"evidence": "exact rational arithmetic",
            "points": points, "phi": list(map(str, phi)), "u": list(map(str, u)),
            "frame_average": str(average), "diagonal_weighted_norm": str(diagonal),
            "continuum_constant_identity": "8*pi * e/(4*pi) = 2*e",
            "grid_constant_identity": "8*pi * pi*e/16 = pi^2*e/2"}


def jacobi(matrix):
    """Cyclic Jacobi diagonalization; floating diagnostic, no interval bounds."""
    n = len(matrix)
    a = [list(map(float, row)) for row in matrix]
    v = [[float(i == j) for j in range(n)] for i in range(n)]
    sweeps = 0
    for sweeps in range(1, 81):
        for p in range(n):
            for q in range(p + 1, n):
                apq = a[p][q]
                if abs(apq) < 2e-15:
                    continue
                tau = (a[q][q] - a[p][p]) / (2 * apq)
                t = math.copysign(1.0, tau) / (abs(tau) + math.sqrt(1 + tau*tau))
                c = 1 / math.sqrt(1 + t*t)
                s = t*c
                app, aqq = a[p][p], a[q][q]
                a[p][p], a[q][q] = app - t*apq, aqq + t*apq
                a[p][q] = a[q][p] = 0.0
                for r in range(n):
                    if r != p and r != q:
                        arp, arq = a[r][p], a[r][q]
                        a[r][p] = a[p][r] = c*arp - s*arq
                        a[r][q] = a[q][r] = s*arp + c*arq
                    vrp, vrq = v[r][p], v[r][q]
                    v[r][p], v[r][q] = c*vrp - s*vrq, s*vrp + c*vrq
        off = max((abs(a[p][q]) for p in range(n) for q in range(p + 1, n)), default=0.0)
        if off < 2e-13:
            break
    else:
        raise AssertionError("Jacobi convergence criterion not met")
    order = sorted(range(n), key=lambda j: a[j][j])
    values = [a[j][j] for j in order]
    columns = [[v[i][j] for i in range(n)] for j in order]
    residual = max((abs(sum(matrix[i][r]*columns[j][r] for r in range(n))
                        - values[j]*columns[j][i])
                    for i in range(n) for j in range(n)), default=0.0)
    orthogonal_error = max((abs(sum(x*y for x, y in zip(columns[i], columns[j])) - int(i == j))
                            for i in range(n) for j in range(n)), default=0.0)
    assert residual < 2e-10 and orthogonal_error < 2e-10
    return values, columns, {"sweeps": sweeps, "maximum_eigenvector_residual": residual,
                             "maximum_orthogonality_error": orthogonal_error}


def shape_data():
    square = {(x, y) for x in range(5) for y in range(5)}
    return [
        ("square_5x5", square),
        ("punctured_square", square - {(2, 2)}),
        ("L_shape", {(x, y) for x, y in square if x < 2 or y < 2}),
        ("dumbbell", {(x, y) for x in list(range(3)) + list(range(6, 9)) for y in range(3)}
         | {(x, 1) for x in range(3, 6)}),
        ("cross", {(x, 0) for x in range(-3, 4)} | {(0, y) for y in range(-3, 4)}),
        ("comb", {(x, 0) for x in range(7)}
         | {(x, y) for x in (0, 2, 4, 6) for y in range(1, 5)}),
        ("serpentine", {(x, y) for x in range(5) for y in (0, 2, 4)} | {(4, 1), (0, 3)}),
        ("ring", {(x, y) for x, y in square if x in (0, 4) or y in (0, 4)}),
        ("mixed_components", {(x, y) for x in list(range(3)) + list(range(6, 9)) for y in range(3)}
         | {(12, 0)}),
        ("singleton", {(0, 0)}),
    ]


def one_shape(name, selected):
    points = sorted(selected)
    n = len(points)
    h = [[4 if i == j else -1 if abs(x-xx)+abs(y-yy) == 1 else 0
          for j, (xx, yy) in enumerate(points)] for i, (x, y) in enumerate(points)]
    edges = [(i, j) for i in range(n) for j in range(i) if h[i][j] == -1]
    values, vectors, quality = jacobi(h)
    density = [0.0]*n
    energy_sum = 0.0
    rows = []
    for m, (energy, vector) in enumerate(zip(values, vectors), 1):
        energy_sum += energy
        density = [x + y*y for x, y in zip(density, vector)]
        phi = [math.sqrt(max(0.0, x)) for x in density]
        density_energy = 4*sum(density) - 2*sum(phi[i]*phi[j] for i, j in edges)
        deficit = m*energy - energy_sum
        defect = energy_sum - density_energy
        surplus = m*energy - density_energy
        cap = max(density)
        weighted_deficit = sum((energy - values[j]) * sum(rho*u*u for rho, u in zip(density, vectors[j]))
                               for j in range(m))
        tol = 2e-9 * max(1.0, m*energy)
        assert deficit >= -tol and defect >= -tol and surplus <= m*energy + tol
        assert cap <= math.pi*math.e*energy/16 + tol
        assert surplus**2 <= 8*math.pi*m*weighted_deficit + tol
        assert weighted_deficit <= cap*deficit + tol
        assert surplus**2 <= math.pi**2*math.e*m*energy*deficit/2 + tol
        # Check the modulation identity at three non-axis-aligned frequencies.
        max_modulation_error = 0.0
        for p in [(0.3, -0.7), (1.2, 0.8), (-2.0, 2.5)]:
            ci = [sum(phi[i]*phi[j] for i, j in edges if points[i][axis] != points[j][axis])
                  for axis in range(2)]
            modulated_energy = 4*sum(density) - 2*sum(
                phi[i]*phi[j]*math.cos(p[0]*(points[i][0]-points[j][0])
                                      + p[1]*(points[i][1]-points[j][1])) for i, j in edges)
            expanded = density_energy + 2*sum(c*(1-math.cos(s)) for c, s in zip(ci, p))
            max_modulation_error = max(max_modulation_error, abs(modulated_energy-expanded))
            assert abs(modulated_energy-expanded) < tol
            assert modulated_energy <= density_energy + m*(p[0]**2+p[1]**2) + tol
        ratio = None if deficit <= 1e-9 else surplus**2/(m*energy*deficit)
        rows.append({"m": m, "E": energy, "tau": deficit, "J": defect, "T": surplus,
                     "density_max": cap, "weighted_deficit": weighted_deficit,
                     "T_squared_over_mE_tau": ratio, "max_modulation_error": max_modulation_error})
    return {"name": name, "vertices": points, "H": h, "eigenvalues": values,
            "eigenvectors_as_columns": vectors, "diagonalization_quality": quality, "cuts": rows}


def main():
    cases = [one_shape(name, shape) for name, shape in shape_data()]
    usable = [(row["T_squared_over_mE_tau"], case["name"], row["m"])
              for case in cases for row in case["cuts"] if row["T_squared_over_mE_tau"] is not None]
    output = {"status": "all checks passed", "exact": exact_frame_check(),
              "diagnostic_status": "floating actual-grid calculations, not rigorous numerical certificates",
              "shapes": len(cases), "initial_cuts": sum(len(c["cuts"]) for c in cases),
              "maximum_observed_ratio_and_case": max(usable),
              "proved_ratio_constant": math.pi**2*math.e/2,
              "evidence_limits": "No finite collection establishes the universal theorem; its full proof is in RESULT.md. Eigenvectors, matrices and all cut data are retained.",
              "cases": cases}
    target = Path(__file__).with_name("checks.json")
    target.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k:v for k,v in output.items() if k not in ("cases", "exact")}, indent=2))


if __name__ == "__main__":
    main()
