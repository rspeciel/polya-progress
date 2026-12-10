"""Diagnostic sine-Galerkin test of the annular shifted radial trace bound.

All eigenvalues here are ordinary floating-point Ritz approximations. No
non-excess conclusion excludes a failure of the continuum inequality.
"""
import ctypes
import json
from pathlib import Path
import numpy as np


def calculate(a, b, size):
    length = np.log(b / a)
    j = np.arange(1, size + 1, dtype=float)[:, None]
    k = j.T
    potential = (2 / length * ((-1.0) ** (j + k) * b * b - a * a)
                 * (1 / (4 + ((j - k) * np.pi / length) ** 2)
                    - 1 / (4 + ((j + k) * np.pi / length) ** 2)))
    matrix = np.diag((j.ravel() * np.pi / length) ** 2) - potential
    eigenvalues = np.linalg.eigvalsh(matrix)
    negative = eigenvalues[eigenvalues < 0]
    roots = np.sqrt(-negative)
    value = float(np.sum(2 * roots + 1))
    target = float((b * b - a * a) / 4)
    return {"a": float(a), "b": float(b), "basis_size": size,
            "negative_ritz_values": negative.tolist(), "nu_lower_approximations": roots.tolist(),
            "shifted_sum_lower_approximation": value, "target": target,
            "ratio": value / target, "computed_slack": target - value}


def radial_births(ratio, count=5):
    """Uncertified zero-order cross-product roots from macOS libm."""
    lib = ctypes.CDLL("/usr/lib/libSystem.B.dylib")
    for name in ["j0", "y0"]:
        fun = getattr(lib, name)
        fun.argtypes = [ctypes.c_double]
        fun.restype = ctypes.c_double

    def cross(b):
        return lib.j0(b) * lib.y0(ratio * b) - lib.y0(b) * lib.j0(ratio * b)

    roots = []
    left = .05
    value_left = cross(left)
    step = .05 / (1 - ratio)
    while len(roots) < count:
        right = left + step
        value_right = cross(right)
        if value_left * value_right < 0:
            lo, hi = left, right
            vlo = value_left
            for _ in range(64):
                mid = (lo + hi) / 2
                vmid = cross(mid)
                if vmid * vlo > 0:
                    lo, vlo = mid, vmid
                else:
                    hi = mid
            roots.append((lo + hi) / 2)
        left, value_left = right, value_right
    return roots


def main():
    ratios = [1e-4, .001, .01, .03, .1, .2, .3, .5, .7, .9, .95]
    radii = np.arange(2.5, 50, .5)
    grid = [calculate(float(q * b), float(b), 180)
            for q in ratios for b in radii]
    largest = sorted(grid, key=lambda row: row["ratio"], reverse=True)[:5]
    refinement = [calculate(row["a"], row["b"], size)
                  for row in largest for size in [256, 384, 512]]
    fixed = [calculate(a, b, size)
             for a, b in [(.25, 5.136027), (1., 5.), (10., 15.), (45., 50.)]
             for size in [96, 180, 256]]
    near_births = []
    for ratio in [.001, .1, .5, .9]:
        for radial_index, birth in enumerate(radial_births(ratio), start=1):
            for multiplier in [1.0001, 1.001]:
                b = birth * multiplier
                for size in [256, 512]:
                    row = calculate(ratio * b, b, size)
                    row.update({"birth_outer_radius": birth,
                                "radial_index": radial_index,
                                "birth_multiplier": multiplier})
                    near_births.append(row)
    result = {"status": "uncertified diagnostics, lower approximations to the tested sum",
              "method": "conforming sine Galerkin with exact analytic potential integrals",
              "energy": 1, "grid_cases": len(grid), "ratio_grid": ratios,
              "outer_radius_grid": [float(v) for v in radii],
              "max_grid_ratio": largest[0], "grid": grid,
              "refinements": refinement, "fixed_checks": fixed,
              "near_radial_births": near_births}
    path = Path(__file__).with_name("shifted_riesz_results.json")
    path.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"output": str(path), "cases": len(grid),
                      "max_grid_ratio": largest[0]["ratio"],
                      "maximum_refinement_ratio": max(x["ratio"] for x in refinement),
                      "near_birth_cases": len(near_births),
                      "maximum_near_birth_ratio": max(x["ratio"] for x in near_births)}, indent=2))


if __name__ == "__main__":
    main()
