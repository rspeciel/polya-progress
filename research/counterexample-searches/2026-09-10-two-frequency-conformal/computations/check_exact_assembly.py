#!/usr/bin/env python3
"""Independent exact Cartesian assembly; floating spectral comparison only.

The real basis is (1-x*x-y*y)*x**i*y**j, i+j <= P.  All integrals,
normalized by pi, are assembled using fractions.Fraction.  Exact rational
LDL pivots establish positive definiteness of these finite K and M matrices.
Conversion to float and scipy's generalized eigenvalues are NOT certified.

Run from the project root with the environment described in the local README:
    PYTHONDONTWRITEBYTECODE=1 python .../check_exact_assembly.py
The default output is the sibling data/exact_assembly_check.json.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
import hashlib
import importlib.util
import json
from math import comb, factorial
from pathlib import Path
import time

import numpy as np
import scipy
from scipy.linalg import eigvalsh
from threadpoolctl import threadpool_limits


Poly = dict[tuple[int, int], F]


def add(*terms: Poly) -> Poly:
    out = defaultdict(F)
    for term in terms:
        for power, coefficient in term.items():
            out[power] += coefficient
    return {power: value for power, value in out.items() if value}


def mul(a: Poly, b: Poly) -> Poly:
    out = defaultdict(F)
    for (i, j), c in a.items():
        for (k, ell), d in b.items():
            out[i + k, j + ell] += c * d
    return {power: value for power, value in out.items() if value}


def scale(a: Poly, coefficient: F) -> Poly:
    return {power: coefficient * value for power, value in a.items()
            if coefficient * value}


def derivative(a: Poly, axis: int) -> Poly:
    out = {}
    for powers, value in a.items():
        degree = powers[axis]
        if degree:
            changed = list(powers)
            changed[axis] -= 1
            out[tuple(changed)] = degree * value
    return out


@lru_cache(maxsize=None)
def moment(i: int, j: int) -> F:
    """Integral_D x^i y^j / pi, including all parity zeros."""
    if i % 2 or j % 2:
        return F(0)
    u, v = i // 2, j // 2
    return F(factorial(2*u) * factorial(2*v),
             4**(u+v) * factorial(u) * factorial(v) * factorial(u+v+1))


def integral(a: Poly) -> F:
    return sum((c * moment(i, j) for (i, j), c in a.items()), F(0))


def real_imag_z_power(n: int) -> tuple[Poly, Poly]:
    real, imag = {}, {}
    for j in range(n + 1):
        if j % 2:
            imag[n-j, j] = F(comb(n, j) * (-1)**((j-1)//2))
        else:
            real[n-j, j] = F(comb(n, j) * (-1)**(j//2))
    return real, imag


def weight_polynomial(m: int, a: F, b: F) -> Poly:
    """Build Re(f')^2+Im(f')^2 directly, without polar harmonics."""
    real_m, imag_m = real_imag_z_power(m)
    real_next, imag_next = real_imag_z_power(m + 1)
    real = add({(0, 0): F(1)}, scale(real_m, a), scale(real_next, b))
    imag = add(scale(imag_m, a), scale(imag_next, b))
    return add(mul(real, real), mul(imag, imag))


@lru_cache(maxsize=None)
def base_data(P: int):
    indices = [(i, total-i) for total in range(P+1)
               for i in range(total+1)]
    bubble = {(0, 0): F(1), (2, 0): F(-1), (0, 2): F(-1)}
    basis = [mul(bubble, {(i, j): F(1)}) for i, j in indices]
    gradients = [(derivative(phi, 0), derivative(phi, 1)) for phi in basis]
    K = [[F(0) for _ in indices] for _ in indices]
    for row, (dx, dy) in enumerate(gradients):
        for col in range(row+1):
            ex, ey = gradients[col]
            K[row][col] = K[col][row] = integral(add(mul(dx, ex), mul(dy, ey)))
    return indices, bubble, K


def mass_matrix(P: int, weight: Poly):
    indices, bubble, _ = base_data(P)
    weighted_bubble_squared = mul(weight, mul(bubble, bubble))

    @lru_cache(maxsize=None)
    def entry(i, j):
        return sum((c * moment(i+k, j+ell)
                    for (k, ell), c in weighted_bubble_squared.items()), F(0))

    return [[entry(i+k, j+ell) for k, ell in indices] for i, j in indices]


def exact_ldl_pivots(matrix):
    """Unpivoted symmetric rational elimination; no float sign decisions."""
    A = [row[:] for row in matrix]
    pivots = []
    for col in range(len(A)):
        pivot = A[col][col]
        if pivot <= 0:
            raise ArithmeticError(f"Nonpositive exact LDL pivot {col}: {pivot}")
        pivots.append(pivot)
        nonzero = [row for row in range(col+1, len(A)) if A[row][col]]
        for ii, row in enumerate(nonzero):
            multiplier = A[row][col] / pivot
            for other in nonzero[ii:]:
                A[other][row] -= multiplier * A[other][col]
                A[row][other] = A[other][row]
    return pivots


def to_float(matrix):
    return np.asarray([[float(entry) for entry in row] for row in matrix])


def lower_triangle(matrix):
    return [[str(matrix[row][col]) for col in range(row+1)]
            for row in range(len(matrix))]


def digest(matrix):
    serialized = json.dumps(lower_triangle(matrix), separators=(",", ":"))
    return hashlib.sha256(serialized.encode("ascii")).hexdigest()


def import_solver(path: Path):
    spec = importlib.util.spec_from_file_location("two_frequency_solver", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def run_checks(solver_path: Path, degrees=(6, 8)):
    solver = import_solver(solver_path)
    cases = [(m, a, b) for m in (1, 2, 3)
             for a, b in ((F(0), F(0)), (F(9, 20), F(0)),
                          (F(9, 20), F(9, 20)))]
    output = {
        "status": "exact finite matrix assembly and positivity; floating spectral comparison",
        "claim_limit": "No continuum eigenvalue lower bound or counterexample certificate is supplied.",
        "basis": "(1-x^2-y^2)*x^i*y^j, i+j <= P; all real monomials",
        "normalization": "K/pi and M/pi; alpha=area/pi; ratio=alpha*mu_k/(4*k)",
        "software": {"numpy": np.__version__, "scipy": scipy.__version__},
        "solver_sha256": hashlib.sha256(solver_path.read_bytes()).hexdigest(),
        "comparison_relative_tolerance": 2e-8,
        "degrees": {}, "runs": [],
    }
    for P in degrees:
        indices, _, K = base_data(P)
        K_pivots = exact_ldl_pivots(K)
        K_float = to_float(K)
        output["degrees"][str(P)] = {
            "dimension": len(indices), "basis_indices": indices,
            "K_lower_triangle_exact": lower_triangle(K),
            "K_sha256": digest(K),
            "K_exact_ldl_pivots_positive": len(K_pivots),
            "K_smallest_exact_ldl_pivot": str(min(K_pivots)),
        }
        for m, a, b in cases:
            t0 = time.monotonic()
            weight = weight_polynomial(m, a, b)
            alpha = F(1) + a*a/F(m+1) + b*b/F(m+2)
            assert integral(weight) == alpha
            M = mass_matrix(P, weight)
            M_pivots = exact_ldl_pivots(M)
            assert all(M[i][j] == M[j][i] for i in range(len(M)) for j in range(len(M)))

            # Independently expand the adjacent-frequency mixed term:
            # ab(z^m conjugate(z)^(m+1)+conjugate(z)^m z^(m+1))
            # = 2ab*x*(x*x+y*y)^m. Its area integral vanishes.
            radial = {(2*(m-j), 2*j): F(comb(m, j)) for j in range(m+1)}
            cross = scale(mul({(1, 0): F(1)}, radial), 2*a*b)
            assert integral(cross) == 0
            no_cross = add(weight, scale(cross, F(-1)))
            M_without_cross = mass_matrix(P, no_cross)
            cross_effect = max(abs(M[i][j]-M_without_cross[i][j])
                               for i in range(len(M)) for j in range(len(M)))
            assert bool(cross_effect) == bool(a*b)

            # Uniform dilation f -> s*f changes only M and alpha by s^2.
            # Establish this algebraically for every matrix entry before
            # performing the secondary floating spectral scaling check.
            dilation = F(7, 5)
            dilated_weight = scale(weight, dilation*dilation)
            dilated_M = mass_matrix(P, dilated_weight)
            assert integral(dilated_weight) == dilation*dilation*alpha
            assert all(dilated_M[i][j] == dilation*dilation*M[i][j]
                       for i in range(len(M)) for j in range(len(M)))

            eigenvalues = eigvalsh(K_float, to_float(M), check_finite=True)
            scaled_eigenvalues = eigvalsh(K_float, to_float(dilated_M), check_finite=True)
            reference = np.asarray(solver.solve(P, m, float(a), float(b)), dtype=float)
            assert eigenvalues.shape == reference.shape == (len(indices),)
            relative = np.abs(eigenvalues-reference)/np.maximum(np.abs(reference), 1.0)
            scaling_relative = np.abs(eigenvalues-float(dilation*dilation)*scaled_eigenvalues)/eigenvalues
            assert np.max(relative) < output["comparison_relative_tolerance"]
            assert np.max(scaling_relative) < output["comparison_relative_tolerance"]
            record = {
                "P": P, "m": m, "a": str(a), "b": str(b), "alpha_exact": str(alpha),
                "area_exact_check_passed": True,
                "mass_symmetry_exact_check_passed": True,
                "dilation_exact_matrix_and_area_checks_passed": True,
                "dilation": str(dilation),
                "cross_term_area_exact": str(integral(cross)),
                "max_cross_term_mass_entry_exact": str(cross_effect),
                "M_exact_ldl_pivots_positive": len(M_pivots),
                "M_smallest_exact_ldl_pivot": str(min(M_pivots)),
                "M_lower_triangle_exact": lower_triangle(M),
                "M_sha256": digest(M),
                "cartesian_generalized_eigenvalues_float": eigenvalues.tolist(),
                "polar_solver_eigenvalues_float": reference.tolist(),
                "maximum_spectrum_relative_difference_float": float(np.max(relative)),
                "maximum_scaling_relative_difference_float": float(np.max(scaling_relative)),
                "elapsed_seconds": time.monotonic()-t0,
            }
            output["runs"].append(record)
            print(json.dumps({key: record[key] for key in
                              ("P", "m", "a", "b", "maximum_spectrum_relative_difference_float",
                               "maximum_scaling_relative_difference_float", "elapsed_seconds")}), flush=True)
    output["all_checks_passed"] = True
    output["case_count"] = len(output["runs"])
    output["maximum_spectrum_relative_difference_float"] = max(
        record["maximum_spectrum_relative_difference_float"] for record in output["runs"])
    return output


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solver", type=Path, default=here/"solver.py")
    parser.add_argument("--output", type=Path, default=here/"data"/"exact_assembly_check.json")
    args = parser.parse_args()
    with threadpool_limits(limits=1):
        results = run_checks(args.solver)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(results, indent=2)+"\n")
    print(f"All {results['case_count']} cases passed. Output: {args.output}")
