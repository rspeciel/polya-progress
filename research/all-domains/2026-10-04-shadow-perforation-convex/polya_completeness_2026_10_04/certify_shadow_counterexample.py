#!/usr/bin/env python3
"""Exact arithmetic certificate for the numerical part of a shadow counterexample.

This certifies a failure of the proposed universal lower bound in the
hypothesis of (B), NOT a failure of the sufficient implication (B) and NOT a
counterexample to Polya. The proof also uses the supplied area-trace identity
and coordinate-cut bound, and the analytic disk projection calculation in
RESULT.md. Those analytic statements are not formalized by this script.

The certificate itself uses only the Python standard library. All comparisons
that establish the counterexample use integers or fractions.Fraction.
"""
from __future__ import annotations
import json
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path


def atan_bounds(x: Q, n: int = 14) -> tuple[Q, Q]:
    """Alternating-series bounds for atan(x), with 0 < x < 1."""
    assert 0 < x < 1 and n % 2 == 0
    upper = sum(((-1)**j * x**(2*j+1) / (2*j+1)
                 for j in range(n+1)), Q(0))
    lower = upper - x**(2*n+3)/(2*n+3)
    return lower, upper


def bessel_f_partial(t: Q, n: int) -> Q:
    """Partial sum for F(t)=J_0(sqrt(t)). Even n: upper, odd n: lower."""
    term = Q(1)
    total = term
    for j in range(1, n+1):
        term *= -t / (4*j*j)
        total += term
    return total


def square_count_sum(L: int) -> tuple[int, int]:
    """Count positive lattice points and sum m^2+n^2 in radius L."""
    assert L > 1
    count = 0
    total = 0
    for m in range(1, L):
        nmax = isqrt(L*L-m*m)
        count += nmax
        total += nmax*m*m+nmax*(nmax+1)*(2*nmax+1)//6
    return count, total


def encode(q: Q) -> dict[str, int | float]:
    return {'numerator': q.numerator, 'denominator': q.denominator,
            'decimal_informational_only': float(q)}


def main() -> None:
    # Machin's identity, justified by the tangent addition formula:
    # pi = 16 atan(1/5) - 4 atan(1/239).
    a5l, a5u = atan_bounds(Q(1, 5))
    a239l, a239u = atan_bounds(Q(1, 239))
    pi_l = 16*a5l-4*a239u
    pi_u = 16*a5u-4*a239l
    assert pi_u < Q(22, 7)
    assert pi_l > Q(223, 71)

    # F'(t) <= -1/4+t/32 < 0 on [0, 579/100], by its alternating
    # series. Thus this sign change encloses its first positive zero a=j_01^2.
    a_l = Q(578318596294678, 10**14)
    a_u = Q(578318596294679, 10**14)
    assert 5 < a_l < a_u < Q(579, 100) < 8
    assert bessel_f_partial(a_l, 17) > 0
    assert bessel_f_partial(a_u, 16) < 0
    assert bessel_f_partial(Q(579, 100), 4) < 0
    beta_l = a_l-16/a_l
    beta_u = a_u-16/a_u
    alpha_l, alpha_u = beta_l/4, beta_u/4
    assert Q(7541362146, 10**10) < alpha_l
    assert alpha_u < Q(7541362147, 10**10)

    L = 200
    disks = 3000
    K, T = square_count_sum(L)
    assert K == 31207 and T == 625285078
    assert 120**2+160**2 == L*L  # E=1 is an actual square eigenvalue.
    S = Q(T, L*L)
    k = K+disks
    r = (S+disks)/k
    assert k == 34207 and Q(1, 2) < r < Q(7, 12)
    assert 4*S-K > 0

    square_cut_lower = 2*K+2*Q(K*K)/(4*S-K)
    coarse_a_upper = Q(579, 100)
    coarse_beta_upper = coarse_a_upper-16/coarse_a_upper
    # A_square/pi=pi*L^2; each ground-state disk contributes a-16/a.
    R_upper = Q(22, 7)*L*L-square_cut_lower+disks*coarse_beta_upper
    B_target = 2*k-2*Q(k*k)/(4*(S+disks)-k)
    gap_lower = B_target-R_upper
    assert R_upper < 10195
    assert B_target > 10374
    assert gap_lower > 180

    # This example is NOT a Polya counterexample at the stated cut.
    area_over_pi_lower = pi_l*L*L+disks*a_l
    assert area_over_pi_lower > 4*k

    # It actually satisfies the weaker linear-tail target discussed in RESULT.
    linear_target = 2*(S+disks)-k
    R_lower = disks*beta_l  # Square tail is nonnegative.
    assert R_lower > linear_target

    out = {
        'status': 'proved numerical inequalities, conditional only on the analytic inputs explicitly stated in RESULT.md',
        'claim': 'Failure of the universal lower bound in the hypothesis of (B); not a failure of the implication (B) and not a Polya counterexample',
        'square_side': '200*pi', 'disk_radius': 'j_(0,1)', 'disk_count': disks,
        'E': 1, 'square_rank': K, 'square_integer_energy_sum': T,
        'square_energy_sum': encode(S), 'rank': k, 'r': encode(r),
        'shadow_upper_bound': encode(R_upper),
        'B_right_hand_side': encode(B_target),
        'strict_failure_margin_lower_bound': encode(gap_lower),
        'linear_shadow_target': encode(linear_target),
        'shadow_lower_bound_from_disks_alone': encode(R_lower),
        'a_lower': encode(a_l), 'a_upper': encode(a_u),
        'alpha_ceiling_lower': encode(alpha_l), 'alpha_ceiling_upper': encode(alpha_u),
        'area_lambda_over_pi_rank_lower': encode(area_over_pi_lower/k),
        'area_lambda_over_pi_rank_upper': encode((pi_u*L*L+disks*a_u)/k),
        'dependencies': 'Python standard library only; no floating-point comparison used in any assertion'
    }
    target = Path(__file__).with_name('shadow_certificate.json')
    target.write_text(json.dumps(out, indent=2)+'\n')
    print('PASS: exact rational shadow counterexample, rank', k)
    print('Square K =', K, '; integer energy sum =', T)
    print('R < 10195; B target > 10374; gap > 180')
    print('R upper (informational decimal):', float(R_upper))
    print('B target (informational decimal):', float(B_target))
    print('gap lower (informational decimal):', float(gap_lower))
    print('0.7541362146 < alpha ceiling < 0.7541362147')
    print('Polya and the weaker linear shadow target both hold at this cut.')
    print('Wrote', target.name)


if __name__ == '__main__':
    main()
