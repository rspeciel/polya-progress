"""Diagnostic quadrature for the ellipse curvature-flow obstruction.

Uses only Python's standard library. No eigenvalues are approximated here.
The analytic proof is in ../RESULT.md; these moments check its constants/signs.
Run: python3 -B ellipse_moments.py
"""

import json
import math


def simpson(fun, lo, hi, n):
    step = (hi - lo) / n
    total = fun(lo) + fun(hi)
    total += 4 * math.fsum(fun(lo + j * step) for j in range(1, n, 2))
    total += 2 * math.fsum(fun(lo + j * step) for j in range(2, n, 2))
    return total * step / 3


def compute(n):
    a, b = 2.0, 1.0
    c2 = a * a - b * b
    upper = a * a / c2

    def h_from_cos2(cos2):
        return math.sqrt(a * a - c2 * cos2)

    h = lambda theta: h_from_cos2(math.cos(theta) ** 2)
    perimeter = simpson(h, 0, 2 * math.pi, n)
    mean_curvature = 2 * math.pi / perimeter
    curvature = lambda theta: a * b / h(theta) ** 3
    dissipation = simpson(
        lambda theta: (curvature(theta) - mean_curvature) ** 2 * h(theta),
        0,
        2 * math.pi,
        n,
    )
    rows = []
    for alpha in (0.001, 0.01, 0.1, 0.5, 1.01, 1.1, 1.3, 1.333):
        if alpha < 1:
            # cos(theta)=sqrt(alpha)*sin(phi) removes both turning singularities.
            # The two symmetric support components give equal contributions.
            lo, hi = -math.pi / 2, math.pi / 2
            cos2 = lambda phi: alpha * math.sin(phi) ** 2
            weight = lambda phi: 1 / (
                h_from_cos2(cos2(phi)) * math.sqrt(1 - cos2(phi))
            )
        else:
            lo, hi = 0, 2 * math.pi
            cos2 = lambda theta: math.cos(theta) ** 2
            weight = lambda theta: 1 / (
                h_from_cos2(cos2(theta)) * math.sqrt(alpha - cos2(theta))
            )
        z = simpson(weight, lo, hi, n)
        fmean = simpson(
            lambda x: (a * b / h_from_cos2(cos2(x)) ** 3 - mean_curvature)
            * weight(x),
            lo,
            hi,
            n,
        ) / z
        pmean = simpson(
            lambda x: (a * b / h_from_cos2(cos2(x))) * weight(x), lo, hi, n
        ) / z
        rows.append(
            {
                "alpha": alpha,
                "mean_curvature_minus_average": fmean,
                "mean_support": pmean,
                "relative_hadamard_rate": 2 * fmean / pmean,
            }
        )
    return {
        "semiaxes": [a, b],
        "panels": n,
        "upper_action": upper,
        "perimeter": perimeter,
        "mean_curvature": mean_curvature,
        "curvature_dissipation": dissipation,
        "grazing_relative_rate": 2 * dissipation / perimeter,
        "minor_axis_relative_rate": 2 * (b / (a * a) - mean_curvature) / b,
        "rows": rows,
    }


if __name__ == "__main__":
    coarse = compute(4096)
    fine = compute(8192)
    error = max(
        abs(x["relative_hadamard_rate"] - y["relative_hadamard_rate"])
        for x, y in zip(coarse["rows"], fine["rows"])
    )
    fine["max_rate_change_on_panel_doubling"] = error
    print(json.dumps(fine, indent=2))
