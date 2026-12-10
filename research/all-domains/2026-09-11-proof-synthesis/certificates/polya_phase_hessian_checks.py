#!/usr/bin/env python3
"""Diagnostic checks for the disk scattering-phase identities.

The theorems in polya_phase_hessian_attempt.tex are analytic.  This script
uses floating-point special functions and finite Fourier sections; its
output is NOT an interval certificate for a scattering problem.

Usage: python polya_phase_hessian_checks.py
Optional independent small-deformation check:
       python polya_phase_hessian_checks.py --shape-check

Requires NumPy and SciPy.  It writes no files.
"""
from __future__ import annotations

import argparse
import math
import numpy as np
from scipy.special import hankel1, h1vp


def modal_data(x: float, orders: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return c_n=Re(x H_n'/H_n), b_n=2/(pi |H_n|^2)."""
    if not math.isfinite(x) or x <= 0:
        raise ValueError("x must be finite and positive")
    v = np.abs(np.asarray(orders, dtype=int))
    H = hankel1(v, x)
    z = x * h1vp(v, x) / H
    # Taking the reciprocal first avoids overflow in |H|^2.
    b = (2.0 / math.pi) * np.abs(1.0 / H) ** 2
    if not np.all(np.isfinite(z)) or not np.all(np.isfinite(b)):
        raise FloatingPointError("Special-function overflow; reduce the cutoff")
    return z.real, b


def quantities(x: float, modes: tuple[int, ...], cutoff: int) -> dict:
    n = np.arange(-cutoff, cutoff + 1)
    c, b = modal_data(x, n)
    B = float(b.sum())
    C0 = float(np.dot(b, c))
    cp, _ = modal_data(x, n + 1)
    C1 = float(np.dot(b, cp))
    hs = []
    for m in modes:
        shifted, _ = modal_data(x, n + m)
        Cm = float(np.dot(b, shifted))
        hs.append((C1 - Cm) / math.pi)
    E = x * x
    return {
        "B": B,
        "C0": C0,
        "C1": C1,
        "translation_residual": C1 + B,
        "Phi_prime": B / (2 * math.pi * E),
        "Phi_second": -(B + C0) / (2 * math.pi * E * E),
        "hessian": hs,
    }


def positive_sum(x: float, m: int, cutoff: int) -> float:
    """Truncated positive formula for (C_m-C_{m+1})/pi."""
    j = np.arange(cutoff + 1)
    c, _ = modal_data(x, j)
    cn, _ = modal_data(x, j + 1)
    _, left = modal_data(x, j - m)
    _, right = modal_data(x, j + m + 1)
    return float(np.sum((c - cn) * (left - right)) / math.pi)


def outgoing_section_phase(x: float, m: int, eps: float,
                           cutoff: int = 40, samples: int = 1024) -> float:
    """Finite-section radial-boundary diagnostic, not a PDE certificate.

    The normalized outgoing boundary matrix is Fourier sampled at
    r(theta)=(1+eps*cos(m*theta))/sqrt(1+eps^2/2).  Its determinant's
    small principal argument gives the phase difference near eps=0.
    No finite-amplitude Rayleigh hypothesis is used in the analytic proof.
    """
    if samples < 4 * (2 * cutoff + 1):
        raise ValueError("Use more Fourier sampling points")
    if abs(eps) >= 0.1:
        raise ValueError("This diagnostic is intended for small deformations")
    theta = 2 * math.pi * np.arange(samples) / samples
    radius = (1 + eps * np.cos(m * theta)) / math.sqrt(1 + eps * eps / 2)
    n = np.arange(-cutoff, cutoff + 1)
    values = hankel1(np.abs(n)[None, :], x * radius[:, None])
    values /= hankel1(np.abs(n), x)[None, :]
    values *= np.exp(1j * theta[:, None] * n[None, :])
    matrix = (np.fft.fft(values, axis=0) / samples)[np.mod(n, samples), :]
    sign, _ = np.linalg.slogdet(matrix)
    return float(np.angle(sign) / math.pi)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shape-check", action="store_true")
    args = parser.parse_args()
    modes = (1, 2, 3, 5, 10, 20)
    print("FLOATING DIAGNOSTICS ONLY: no validated infinite-tail bound.")
    print("x; Phi'(x^2); Phi''(x^2); |C1+B|; H1,H2,H3,H5,H10,H20")
    for x in (0.05, 0.2, 1.0, 3.0, 10.0, 30.0, 100.0):
        cutoff = int(x + 45 + 5 * math.sqrt(x))
        q = quantities(x, modes, cutoff)
        q2 = quantities(x, modes, cutoff + 5)
        discrepancy = max(abs(a-b) for a, b in zip(q["hessian"], q2["hessian"]))
        if discrepancy > 1e-8 * (1 + max(q["hessian"])):
            raise ArithmeticError("Diagnostic cutoff check failed")
        if q["Phi_prime"] <= 0.25 or q["Phi_second"] >= 0:
            raise ArithmeticError("Diagnostic sign check failed")
        if min(q["hessian"][1:]) <= 0:
            raise ArithmeticError("Diagnostic Hessian sign check failed")
        print(f"{x:g}; {q['Phi_prime']:.12g}; {q['Phi_second']:.12g}; "
              f"{abs(q['translation_residual']):.3g}; "
              + ", ".join(f"{v:.12g}" for v in q["hessian"]))
        for m in (1, 2, 4):
            qadj = quantities(x, (m, m+1), cutoff)
            difference = qadj["hessian"][1] - qadj["hessian"][0]
            pos = positive_sum(x, m, cutoff)
            if not math.isclose(difference, pos, rel_tol=1e-8, abs_tol=1e-9):
                raise ArithmeticError("Positive-sum identity diagnostic failed")
    if args.shape_check:
        print("\nSmall-deformation check: x,m; analytic series; quotients at eps=.005,.0025")
        for x in (0.2, 1.0, 3.0, 10.0):
            for m in (2, 3, 5):
                hessian = quantities(x, (m,), 60)["hessian"][0]
                quotients = [2 * outgoing_section_phase(x, m, ep) / ep**2
                             for ep in (0.005, 0.0025)]
                print(f"{x:g},{m}; {hessian:.12g}; "
                      + ", ".join(f"{v:.12g}" for v in quotients))
    print("\nAll requested diagnostic checks completed.")


if __name__ == "__main__":
    main()
