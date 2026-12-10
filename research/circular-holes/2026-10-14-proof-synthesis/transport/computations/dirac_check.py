#!/usr/bin/env python3
"""Replay the annular Dirac-channel diagnostic with Python's standard library.

Run:
    python3 -B dirac_check.py > dirac_check_results.json

This is floating-point diagnostic evidence, not an interval certificate.
The equations, 3,000 steps, and evaluation order reproduce the inline
calculation recorded in ../RESULT.md.
"""

import json
import math


LENGTH = math.log(2)
STEPS = 3000
FREQUENCIES = [0.01, 0.001, 0.0001]


def multiply(a, b):
    return [
        [sum(a[i][r] * b[r][j] for r in range(2)) for j in range(2)]
        for i in range(2)
    ]


def add(a, b, scale=1):
    return [
        [a[i][j] + scale * b[i][j] for j in range(2)]
        for i in range(2)
    ]


def adjoint(a):
    return [[a[j][i].conjugate() for j in range(2)] for i in range(2)]


def generator(k, steps=STEPS):
    """Compute G(k) in the fixed orthonormal zero-energy F/H basis."""
    transfer = [[1 + 0j, 0j], [0j, 1 + 0j]]
    sensitivity = [[0j] * 2 for _ in range(2)]
    dt = LENGTH / steps

    def rhs(t, y, p):
        h = math.exp(t)
        coefficient = [[0.5, 1j * k * h], [1j * k * h, -0.5]]
        derivative = [[0, 1j * h], [1j * h, 0]]
        return (
            multiply(coefficient, y),
            add(multiply(coefficient, p), multiply(derivative, y)),
        )

    for j in range(steps):
        t = j * dt
        a, b = rhs(t, transfer, sensitivity)
        c, d = rhs(
            t + dt / 2,
            add(transfer, a, dt / 2),
            add(sensitivity, b, dt / 2),
        )
        e, f = rhs(
            t + dt / 2,
            add(transfer, c, dt / 2),
            add(sensitivity, d, dt / 2),
        )
        g, h = rhs(
            t + dt, add(transfer, e, dt), add(sensitivity, f, dt)
        )
        for i in range(2):
            for q in range(2):
                transfer[i][q] += dt / 6 * (
                    a[i][q] + 2 * c[i][q] + 2 * e[i][q] + g[i][q]
                )
                sensitivity[i][q] += dt / 6 * (
                    b[i][q] + 2 * d[i][q] + 2 * f[i][q] + h[i][q]
                )

    # Convert (f,g) transfer data to r=(f+g)/sqrt(2), s=(f-g)/sqrt(2).
    rotation = [[2 ** -0.5, 2 ** -0.5], [2 ** -0.5, -(2 ** -0.5)]]
    m = multiply(multiply(rotation, transfer), rotation)
    p = multiply(multiply(rotation, sensitivity), rotation)
    denominator = m[1][1]
    denominator_derivative = p[1][1]

    # Incoming b=(r(0),s(L)); outgoing c=(s(0),r(L))=S(k)b.
    scattering = [
        [-m[1][0] / denominator, 1 / denominator],
        [1 / denominator, m[0][1] / denominator],
    ]
    scattering_derivative = [
        [
            (-p[1][0] * denominator + m[1][0] * denominator_derivative)
            / denominator**2,
            -denominator_derivative / denominator**2,
        ],
        [
            -denominator_derivative / denominator**2,
            (p[0][1] * denominator - m[0][1] * denominator_derivative)
            / denominator**2,
        ],
    ]
    value = multiply(adjoint(scattering), scattering_derivative)
    value = [[-1j * x for x in row] for row in value]

    # Columns are b_F and b_H from the analytic proof.
    constant = (4 / 3) ** 0.5
    basis = [
        [constant / 2, constant / math.sqrt(2)],
        [constant / math.sqrt(2), -constant / 2],
    ]
    return multiply(multiply(adjoint(basis), value), basis)


def encode_matrix(matrix):
    return [[[x.real, x.imag] for x in row] for row in matrix]


def main():
    gamma = 4 / (3 * math.sqrt(2)) * (1.5 - 2 * LENGTH)
    zero = generator(0)
    samples = []
    for k in FREQUENCIES:
        value = generator(k)
        difference = add(value, zero, -1)
        quotient = [[x / k for x in row] for row in difference]
        samples.append(
            {
                "k": k,
                "generator": encode_matrix(value),
                "difference_quotient": encode_matrix(quotient),
                "off_diagonal_imaginary_quotient": quotient[0][1].imag,
            }
        )

    receipt = {
        "status": "floating-point diagnostic; not a rigorous interval certificate",
        "replay": "saved-script replay of the earlier inline calculation",
        "geometry": {"inner_radius": 1, "outer_radius": 2},
        "angular_channel": 0.5,
        "radial_coordinate": "t=log(r), 0<=t<=log(2)",
        "method": "classical RK4 for transfer and exact k-sensitivity ODEs",
        "uniform_steps": STEPS,
        "length": LENGTH,
        "gamma_formula": "4/(3*sqrt(2)) * (3/2 - 2*log(2))",
        "gamma_float": gamma,
        "complex_matrix_encoding": "each entry is [real, imaginary]",
        "generator_zero": encode_matrix(zero),
        "samples": samples,
        "limits": [
            "ordinary Python double-precision arithmetic",
            "no discretization error enclosure",
            "no interval arithmetic",
            "analytic proof in RESULT.md does not depend on these values",
        ],
    }
    print(json.dumps(receipt, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
