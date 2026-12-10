#!/usr/bin/env python3
"""Independent small-mesh controls; print JSON and create no files.

Requires the same NumPy/SciPy environment as solver.py. Geometry and
hole/trace checks use exact fractions. The independent assembly integrates
reference P2 polynomials using check_local_exact.py, constructs unquotiented
full-cell matrices, and only then applies an explicit complex Bloch map.
Global matrix comparisons and eigensolves use floating point.
"""

import sys
sys.dont_write_bytecode = True
import json
import math
from fractions import Fraction as F
import solver
import check_local_exact as independent
import numpy as np


def main():
    out = {"status": "all_checks_passed", "checks": {}}
    checks = out["checks"]
    for n in (1, 2, 3, 4):
        mesh = solver.make_mesh(n)

        def bary(p):
            return (1 - p[0] - p[1], p[0], p[1])

        assert len(mesh["triangles"]) == 13 * n * n
        assert mesh["dim"] == 26 * n * n - 3 * n - 1
        assert len(mesh["hole_nodes"]) == 6 * n
        assert all(max(bary(p)) == (2 + F(7, 50)) / 6
                   for p in mesh["hole_nodes"])
        for axis in (0, 1):
            other = 1 - axis
            low = {p[other] for p in mesh["nodes"] if p[axis] == 0}
            high = {p[other] for p in mesh["nodes"] if p[axis] == 1}
            assert low == high and len(low) == 4 * n + 1
            assert low == {F(j, 4 * n) for j in range(4 * n + 1)}
        checks["exact_mesh_n%d" % n] = {
            "dim": mesh["dim"], "triangles": len(mesh["triangles"]),
            "hole_nodes": len(mesh["hole_nodes"]),
            "trace_nodes_per_side": 4 * n + 1,
            "all_hole_nodes_on_exact_boundary": True,
            "opposite_trace_coordinates_match": True,
        }

    mesh = solver.make_mesh(1)
    count = len(mesh["nodes"])
    ids = {p: i for i, p in enumerate(mesh["nodes"])}
    full_k = np.zeros((count, count))
    full_m = np.zeros((count, count))
    for ns in mesh["local_nodes"]:
        vertices = [(2 * p[0] + p[1], F(7, 4) * p[1]) for p in ns[:3]]
        local_m, local_k = independent.integrated_matrices(vertices)
        idx = [ids[p] for p in ns]
        full_k[np.ix_(idx, idx)] += np.array(local_k, dtype=float)
        full_m[np.ix_(idx, idx)] += np.array(local_m, dtype=float)

    theta = np.array([0.372, 1.197])
    projection = np.zeros((count, mesh["dim"]), dtype=complex)
    for i, p in enumerate(mesh["nodes"]):
        if p in mesh["hole_nodes"]:
            continue
        rep = tuple(q - F(int(q)) for q in p)
        projection[i, mesh["reps"].index(rep)] = np.exp(
            1j * sum(theta[j] * int(p[j]) for j in (0, 1)))
    k, m = solver.matrices(mesh, theta)
    stiffness_error = float(np.abs(projection.conj().T @ full_k @ projection
                                   - k.toarray()).max())
    mass_error = float(np.abs(projection.conj().T @ full_m @ projection
                              - m.toarray()).max())
    assert stiffness_error < 1e-12 and mass_error < 1e-14
    checks["independent_global_n1"] = {
        "theta": theta.tolist(), "stiffness_max_error": stiffness_error,
        "mass_max_error": mass_error,
        "method": "Independent exact local integration, floating full-cell assembly, explicit P* K P and P* M P",
    }
    for label, matrix in (("K", k), ("M", m)):
        error = float(np.abs((matrix - matrix.conj().T).toarray()).max())
        assert error < 1e-12
        checks[label + "_hermitian_max_error"] = error

    mesh = solver.make_mesh(2)
    dense, dense_diagnostics, _ = solver.solve(mesh, theta, k=20, method="dense")
    sparse, sparse_diagnostics, _ = solver.solve(mesh, theta, k=20, method="sparse")
    reversed_phase, _, _ = solver.solve(mesh, -theta, k=20, method="dense")
    period_shifted, _, _ = solver.solve(mesh, theta + 2 * np.pi * np.array([1, -2]),
                                      k=20, method="dense")
    errors = {
        "dense_sparse_first20_max_error": float(np.abs(dense - sparse).max()),
        "time_reversal_max_error": float(np.abs(dense - reversed_phase).max()),
        "phase_periodicity_max_error": float(np.abs(dense - period_shifted).max()),
    }
    assert max(errors.values()) < 1e-8
    assert sparse_diagnostics["relative_residual_max"] < 1e-9
    assert sparse_diagnostics["mass_orthogonality_max"] < 1e-9
    checks["floating_spectral_n2"] = {
        "theta": theta.tolist(), **errors,
        "dense_first20": dense.tolist(), "sparse_first20": sparse.tolist(),
        "dense_diagnostics": dense_diagnostics,
        "sparse_diagnostics": sparse_diagnostics,
    }

    # Analytic check that the [-12,12]^2 free reciprocal box contains the
    # first 52 modes for theta in [0,2*pi)^2 and h=7/4. If |m_i|>=13,
    # |q| >= 24*pi/max(|v1|,|v2|)=96*pi/sqrt(65). Meanwhile the 63
    # modes m in [-4,4], n in [-3,3] all have |q|^2 <=
    # (5*pi)^2+(48*pi/7)^2, strictly below that omitted-mode bound.
    omitted_lower_coefficient = F(9216, 65)
    included_upper_coefficient = F(25) + F(2304, 49)
    assert 9 * 7 >= 52
    assert included_upper_coefficient < omitted_lower_coefficient
    checks["analytic_free_reciprocal_cutoff"] = {
        "scope": "h=7/4, theta in [0,2*pi)^2, first 52 modes",
        "enumeration_box": "[-12,12]^2",
        "omitted_energy_lower_bound_coefficient_of_pi_squared": str(omitted_lower_coefficient),
        "63_included_modes_energy_upper_bound_coefficient_of_pi_squared": str(included_upper_coefficient),
        "exact_bound_comparison_passed": True,
        "interpretation": "Certifies the index truncation analytically; numerical values still use floating pi and arithmetic.",
    }

    free_controls = []
    for phase in (np.array([0., 0.]), np.array([math.pi, math.pi]),
                  np.array([2 * math.pi * (12.5 / 13)] * 2)):
        enlarged = []
        for i in range(-24, 25):
            for j in range(-24, 25):
                x = (phase[0] + 2 * math.pi * i) / 2
                y = (phase[1] + 2 * math.pi * j - (phase[0] + 2 * math.pi * i) / 2) / 1.75
                enlarged.append(x * x + y * y)
        small = solver.free_spectrum(phase, k=52)
        large = np.sort(enlarged)[:52]
        error = float(np.abs(large - small).max())
        assert error == 0
        free_controls.append({"theta": phase.tolist(), "first52_max_error": error,
                              "first_eigenvalue": float(small[0]),
                              "eigenvalue_52": float(small[-1])})
    checks["floating_free_reciprocal_cutoff_controls"] = free_controls
    out["scope"] = (
        "Exact geometric node checks and analytic reciprocal-index bound; floating global assembly and spectral controls. "
        "No eigenvalue enclosure, no-missed-mode certificate, phase-integration certificate, or Polya certificate.")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
