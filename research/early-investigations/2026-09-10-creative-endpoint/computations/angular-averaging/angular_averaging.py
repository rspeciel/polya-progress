#!/usr/bin/env python3
"""Reconstructed angular-frame diagnostics; floating point, not certification.

Run from any directory. Requires Python's standard library only and writes JSON
to standard output. The original exploratory scratch program was not retained.
This reconstruction follows the formulas and parameters preserved in the task.
"""

import argparse
import cmath
import json
import math
import platform
import sys
from datetime import datetime, timezone


def bessel_j(order, z):
    """Elementary J_0/J_1 series; absolute next-term cutoff 1e-17, max 70 terms."""
    if order not in (0, 1):
        raise ValueError("Only orders zero and one are implemented")
    term = 1.0 if order == 0 else z / 2.0
    terms = [term]
    for k in range(1, 70):
        term *= -(z * z / 4.0) / (k * (k + order))
        terms.append(term)
        if abs(term) < 1e-17:
            return math.fsum(terms)
    raise ArithmeticError("Bessel series did not meet the stated cutoff")


def square_samples(n):
    eigenvalue = 2.0 * math.pi**2
    samples = []
    for i in range(n):
        x = (i + 0.5) / n
        sx, cx = math.sin(math.pi * x), math.cos(math.pi * x)
        for j in range(n):
            y = (j + 0.5) / n
            sy, cy = math.sin(math.pi * y), math.cos(math.pi * y)
            u = 2.0 * sx * sy
            du = complex(2.0 * math.pi * cx * sy,
                         2.0 * math.pi * sx * cy)
            samples.append((x, y, u, du, 1.0 / n**2))
    return eigenvalue, samples


def disk_samples(n):
    root = 2.404825557695773
    eigenvalue = root**2
    normalization = 1.0 / (math.sqrt(math.pi) * abs(bessel_j(1, root)))
    samples = []
    for i in range(n):
        r = (i + 0.5) / n
        u = normalization * bessel_j(0, root * r)
        radial_derivative = -normalization * root * bessel_j(1, root * r)
        weight = r * (1.0 / n) * (2.0 * math.pi / (2 * n))
        for j in range(2 * n):
            angle = 2.0 * math.pi * j / (2 * n)
            ca, sa = math.cos(angle), math.sin(angle)
            samples.append((r * ca, r * sa, u,
                            radial_derivative * complex(ca, sa), weight))
    return eigenvalue, samples


def rank_one_case(domain, n, number_of_angles, keep_gram=True):
    eigenvalue, samples = (square_samples(n) if domain == "unit_square"
                           else disk_samples(n))
    frequency = math.sqrt(eigenvalue)
    scale = 1.0 / math.sqrt(2.0 * eigenvalue)
    columns = []
    for j in range(number_of_angles):
        angle = 2.0 * math.pi * j / number_of_angles
        ca, sa = math.cos(angle), math.sin(angle)
        derivative_of_phase = complex(-frequency * sa, frequency * ca)
        column = [cmath.exp(1j * frequency * (ca * x + sa * y))
                  * (du + derivative_of_phase * u) * scale * math.sqrt(weight)
                  for x, y, u, du, weight in samples]
        columns.append(column)

    gram = [[0j] * number_of_angles for _ in range(number_of_angles)]
    for i in range(number_of_angles):
        for j in range(i, number_of_angles):
            products = [a.conjugate() * b
                        for a, b in zip(columns[i], columns[j])]
            value = complex(math.fsum(z.real for z in products),
                            math.fsum(z.imag for z in products))
            gram[i][j], gram[j][i] = value, value.conjugate()
    trace = 2.0 * math.fsum(gram[i][i].real
                          for i in range(number_of_angles)) / number_of_angles
    trace_squared = (4.0 / number_of_angles**2
                     * math.fsum(abs(z)**2 for row in gram for z in row))
    result = {
        "domain": domain,
        "rank": 1,
        "n": n,
        "modulation_angles": number_of_angles,
        "spatial_points": len(samples),
        "eigenvalue": eigenvalue,
        "trace_Gamma": trace,
        "trace_Gamma_squared": trace_squared,
        "maximum_column_squared_norm_error": max(
            abs(gram[i][i].real - 1.0) for i in range(number_of_angles)),
        "maximum_opposite_modulation_inner_product": max(
            abs(gram[i][(i + number_of_angles // 2) % number_of_angles])
            for i in range(number_of_angles)),
        "quadrature": ("midpoints in both Cartesian coordinates"
                       if domain == "unit_square"
                       else "radial midpoints, 2n uniform angles beginning at zero"),
        "modulation_angle_origin": 0.0,
        "status": "reconstructed floating-point diagnostic; uncertified",
    }
    if keep_gram:
        result["weighted_column_gram_real_imag"] = [
            [[z.real, z.imag] for z in row] for row in gram]
    return result


def old_profile_case(radial_nodes, angle_nodes):
    lower, upper = 2.0, 3.0
    for _ in range(80):
        middle = (lower + upper) / 2.0
        if middle - 2.0 * math.log1p(middle) > 0:
            upper = middle
        else:
            lower = middle
    y = (lower + upper) / 2.0
    cutoff = 1.0 + math.sqrt(y)
    step = cutoff / radial_nodes
    angular_cosines = [math.cos(2.0 * math.pi * (j + 0.5) / angle_nodes)
                       for j in range(angle_nodes)]
    trace_terms, square_terms = [], []
    for i in range(radial_nodes):
        q = (i + 0.5) * step
        radii_squared = [q * q + 1.0 - 2.0 * q * ca
                         for ca in angular_cosines]
        phi_mean = math.fsum(1.0 / (1.0 + s) if s <= y else 0.0
                             for s in radii_squared) / angle_nodes
        h = q * q * phi_mean
        weight = 2.0 * q * step
        trace_terms.append(weight * h)
        square_terms.append(weight * h * h)
    return {
        "radial_nodes": radial_nodes,
        "angular_nodes": angle_nodes,
        "positive_root_y": y,
        "radial_cutoff": cutoff,
        "normalized_trace_integral": (2.0 / y) * math.fsum(trace_terms),
        "normalized_squared_lower_integral": (2.0 / y) * math.fsum(square_terms),
        "radial_rule": "uniform midpoints on [0,1+sqrt(y)]",
        "angular_rule": "uniform midpoints on [0,2pi]",
        "status": "reconstructed floating-point diagnostic; uncertified",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--omit-gram", action="store_true",
                        help="omit the four full weighted-column Gram matrices")
    args = parser.parse_args()
    rank_one = [rank_one_case(domain, n, angles, not args.omit_gram)
                for n, angles in ((18, 32), (30, 48))
                for domain in ("unit_square", "unit_disk")]
    result = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "python_version": platform.python_version(),
        "implementation": platform.python_implementation(),
        "program_provenance": "new reconstruction; original scratch script unavailable",
        "verification_level": "floating-point quadrature only; no interval error bounds",
        "heuristic_bulk_constant": 2.0 - 8.0 / math.pi**2,
        "rank_one_cases": rank_one,
        "old_profile_cases": [old_profile_case(n, n) for n in (400, 900)],
    }
    json.dump(result, sys.stdout, indent=2, allow_nan=False)
    sys.stdout.write("\n")


if __name__ == "__main__":
    main()
