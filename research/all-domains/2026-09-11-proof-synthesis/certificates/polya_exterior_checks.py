#!/usr/bin/env python3
"""Exact arithmetic and optional diagnostics for polya_exterior_attempt.tex.

The default run uses only Python's standard library.  It verifies the rational
inequalities in the finite soft-barrier certificate.  It does not replace the
analytic estimates or establish a Dirichlet Polya counterexample.

With --diagnostics, SciPy is used for non-certified radial scattering values
and the second Born coefficient.  These floating-point outputs are not used
in any proof.
"""
from __future__ import annotations

import argparse
from fractions import Fraction as F
from math import factorial


def exact_checks() -> None:
    pi_lower = 4 * sum((F((-1) ** j, 2 * j + 1) for j in range(8)), F(0))
    assert pi_lower > 3  # Alternating arctan series: this partial sum is below pi.
    assert F(22, 7) ** 2 < 10
    # The analytic proof of pi < 22/7 is the positive integral recorded in the note.
    assert sum((F(3, 4) ** j / factorial(j) for j in range(4)), F(0)) > 2
    # Together with the positive artanh series, these give 2/3 < log(2) < 3/4.
    hs_squared_bound = F(10, 1024) + (F(3, 2) ** 2 + F(3, 2) + F(1, 2)) / 256
    assert hs_squared_bound == F(27, 1024) < F(1, 36)
    second_order = F(667, 2**20)
    remainder = F(1, 1620)
    threshold_gap = second_order - remainder
    assert threshold_gap == F(7991, 424673280)
    assert threshold_gap > F(1, 60000)

    d = F(1, 10000)
    g = 1 + d
    assert d * (4 + d) < F(9, 5)
    # (1+d)^3/(1-d/5) <= 1+5d under the preceding inequality.
    assert g**3 / (1 - d / 5) < 1 + 5 * d
    strict_barrier_gap = threshold_gap - d * (F(1, 64) + F(1, 324))
    assert strict_barrier_gap == F(299849, 17694720000)
    assert strict_barrier_gap > F(1, 60000)
    direct_gap = g*g*second_order - d/F(64) - g**3/(1944*(1-g/F(6)))
    assert direct_gap > strict_barrier_gap

    print('All exact rational checks passed.')
    print('HS squared upper bound:', hs_squared_bound, '< 1/36')
    print('Certified phase deficit at height 1 exceeds:', threshold_gap)
    print('Certified phase deficit at height 10001/10000 exceeds:', strict_barrier_gap)
    print('Both exceed 1/60000.  These are SOFT-POTENTIAL statements, not')
    print('counterexamples to the Dirichlet domain inequality.')


def diagnostics() -> None:
    try:
        import numpy as np
        from scipy.integrate import quad
        from scipy.special import iv, ivp, jv, jvp, yv, yvp
    except ImportError as exc:
        raise SystemExit('Optional diagnostics require NumPy and SciPy.') from exc

    radius, energy = 0.25, 1.0
    k = energy ** 0.5
    order_count = 20
    print('\nNON-CERTIFIED radial diagnostics (20 angular orders):')
    for height in (0.001, 0.01, 0.1, 0.5, 1.0, 1.0001):
        phase_sum = 0.0
        for n in range(order_count):
            if height < energy:
                q = (energy-height)**0.5
                ell = q*jvp(n, q*radius)/jv(n, q*radius)
            elif height == energy:
                ell = n/radius
            else:
                q = (height-energy)**0.5
                ell = q*ivp(n, q*radius)/iv(n, q*radius)
            numerator = k*jvp(n, k*radius)-ell*jv(n, k*radius)
            denominator = k*yvp(n, k*radius)-ell*yv(n, k*radius)
            # At these small radii the phase is on the branch continued from zero.
            phase_sum += (1 if n == 0 else 2)*np.arctan2(numerator, denominator)
        xi = -phase_sum/np.pi
        classical = min(height, energy)*radius*radius/4
        print(f'height={height:.6g} xi={xi:.15g} classical={classical:.15g}'
              f' deficit={xi-classical:.12g}')

    a = [np.arctan2(jv(n, radius), -yv(n, radius))/np.pi
         for n in range(order_count + 1)]
    hard = a[0] + 2*sum(a[1:])
    threshold = a[1] + 2*sum(a[2:])
    print(f'hard-disk phase: {hard:.15g}; area budget: {radius**2/4:.15g}')
    print(f'threshold-height phase from angular-order shift: {threshold:.15g}')

    def integrand(t: float) -> float:
        q = 2*k*np.cosh(t)
        return 0.5*(radius*jv(1, radius*q)/q)**2

    born, quadrature_error = quad(integrand, 0, 12, epsabs=1e-12, limit=300)
    print(f'second Born coefficient, floating quadrature: {born:.15g}')
    print(f'quad error estimate (not interval arithmetic): {quadrature_error:.3g}')
    print('The non-certified outputs above are diagnostic only; the proof uses')
    print('the rational certificate and analytic operator bounds in the note.')


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--diagnostics', action='store_true',
                        help='also run non-certified SciPy radial calculations')
    args = parser.parse_args()
    exact_checks()
    if args.diagnostics:
        diagnostics()


if __name__ == '__main__':
    main()
