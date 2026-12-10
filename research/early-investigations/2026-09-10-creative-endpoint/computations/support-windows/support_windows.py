#!/usr/bin/env python3
"""Diagnostic common-support concentration matrices on the unit square.

Nyström values are not spectral certificates. The optional sine-basis
restriction is conforming for the bounded concentration operator, but its
integrals are floating-point quadrature and are not certified either.
"""
import argparse
import json
import platform

import numpy as np
import scipy
from numpy.polynomial.legendre import leggauss
from scipy.linalg import eigh
from scipy.special import j1


def concentration_nystrom(energy, n):
    x, w = leggauss(n)
    x, w = (x + 1) / 2, w / 2
    xx, yy = np.meshgrid(x, x)
    weights = np.sqrt(np.outer(w, w).ravel())
    points = np.column_stack([xx.ravel(), yy.ravel()])
    distances = np.sqrt(((points[:, None, :] - points[None, :, :]) ** 2).sum(axis=2))
    radius = np.sqrt(energy)
    kernel = np.empty_like(distances)
    np.divide(radius * j1(radius * distances), 2 * np.pi * distances,
              out=kernel, where=distances > 0)
    np.fill_diagonal(kernel, energy / (4 * np.pi))
    return kernel * weights[:, None] * weights[None, :]


def nystrom_run(n, factors):
    first_energy = 2 * np.pi ** 2
    one_window = []
    for alpha in [1, 1.25, 1.5, 2, 3, 4, 6, 8, 12]:
        matrix = concentration_nystrom(alpha * first_energy, n)
        nu2 = float(eigh(matrix, subset_by_index=[n*n - 2, n*n - 2], eigvals_only=True)[0])
        one_window.append(dict(alpha=alpha, nu2=nu2, required_upper=1 - 1 / alpha,
                               difference=nu2 - (1 - 1 / alpha)))
    two_windows = []
    for factor in factors:
        energy = factor * first_energy
        budget = energy / (4 * np.pi)
        matrix = concentration_nystrom(energy, n) + 2 * concentration_nystrom(3 * energy, n)
        values = eigh(matrix, eigvals_only=True)
        index = int(budget)
        kappa = float(values[-index - 1])
        two_windows.append(dict(factor=factor, energy=energy, area_budget=budget,
                                n_greater_than_2=int((values > 2).sum()),
                                kappa_floor_budget_plus_1=kappa,
                                inferred_energy_ratio=3-kappa,
                                top_eigenvalues=values[-min(index+6, len(values)):][::-1].tolist()))
    return dict(kind="nystrom", n_per_coordinate=n, one_window=one_window, two_windows=two_windows)


def sine_transform(n, frequency):
    a, b = frequency - n * np.pi, frequency + n * np.pi
    return np.sqrt(2)/(2j) * (np.exp(-.5j*a)*np.sinc(a/(2*np.pi))
                             - np.exp(-.5j*b)*np.sinc(b/(2*np.pi)))


def sine_run(degree, radial_order, angular_order):
    energy = 4 * np.pi**2
    x, w = leggauss(radial_order)
    theta = 2 * np.pi * np.arange(angular_order) / angular_order
    matrix = np.zeros((degree**2, degree**2), dtype=complex)
    for factor, coefficient in [(1, 1), (3, 2)]:
        radius = np.sqrt(factor * energy)
        radial = (x+1)*radius/2
        weights = np.repeat(w*radius/2*radial*2*np.pi/angular_order, angular_order)
        xi = (radial[:, None]*np.cos(theta)[None, :]).ravel()
        eta = (radial[:, None]*np.sin(theta)[None, :]).ravel()
        fx = np.asarray([sine_transform(n, xi) for n in range(1, degree+1)])
        fy = np.asarray([sine_transform(n, eta) for n in range(1, degree+1)])
        vectors = np.asarray([fx[i]*fy[j] for i in range(degree) for j in range(degree)])/(2*np.pi)
        matrix += coefficient * (vectors * weights[None, :]) @ vectors.conj().T
    values = eigh(matrix, eigvals_only=True)
    return dict(kind="sine_restriction", degree_per_coordinate=degree,
                radial_order=radial_order, angular_order=angular_order,
                energy=energy, area_budget=energy/(4*np.pi),
                n_greater_than_2=int((values > 2).sum()),
                top_eigenvalues=values[-10:][::-1].tolist(),
                imaginary_residual=float(np.max(np.abs(matrix.imag))))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--n", type=int, default=22)
    parser.add_argument("--factors", type=float, nargs="+", default=[1, 2])
    parser.add_argument("--sine", action="store_true")
    parser.add_argument("--degree", type=int, default=6)
    parser.add_argument("--radial", type=int, default=60)
    parser.add_argument("--angular", type=int, default=96)
    args = parser.parse_args()
    results = sine_run(args.degree, args.radial, args.angular) if args.sine else nystrom_run(args.n, args.factors)
    print(json.dumps(dict(status="diagnostic_not_certified", python=platform.python_version(),
                          numpy=np.__version__, scipy=scipy.__version__, results=results), indent=2))


if __name__ == "__main__":
    main()
