#!/usr/bin/env python3
"""Inclusive radial counts using rational series and validated Taylor ODEs.

Python standard library only. No floating-point sign decisions, special-function
library, or mesh-only root-completeness assumption. See ../PROOF.md.
"""
import argparse
from fractions import Fraction as F
import hashlib
import json
from pathlib import Path
import time


def plus(x, y):
    return x[0] + y[0], x[1] + y[1]


def scale(c, x):
    if c >= 0:
        return c*x[0], c*x[1]
    return c*x[1], c*x[0]


def rounded(x, bits):
    d = 1 << bits
    a, b = x[0]*d, x[1]*d
    return F(a.numerator//a.denominator, d), F(-((-b.numerator)//b.denominator), d)


def maxnorm(*xs):
    return max(abs(z) for x in xs for z in x)


def sign(x):
    assert x[0] > 0 or x[1] < 0, 'Unresolved sign: increase certificate precision/order.'
    return 1 if x[0] > 0 else -1


def ceil(x):
    return -((-x.numerator)//x.denominator)


def bessel_normalized(n, x, terms=160):
    """Enclose S_n=2^n n! J_n(x)/x^n and its normalized x derivative.

    All sums are exact Fractions. Alternating tails start at j=terms.
    D_n=n*S_n+x*S_n'=2^n n! x J_n'(x)/x^n.
    """
    assert x > 0 and n >= 0
    z = x*x/4
    term, s, d = F(1), F(0), F(0)
    for j in range(terms):
        s += term
        d += (n+2*j)*term
        term *= -z/F((j+1)*(n+j+1))
    # From j=terms onwards both unsigned series decrease geometrically.
    assert z < (terms+1)*(n+terms+1)
    ratio_d = z*F(n+2*terms+2, n+2*terms)/F((terms+1)*(n+terms+1))
    assert ratio_d < 1
    tail_d = (n+2*terms)*term
    return (min(s, s+term), max(s, s+term)), (min(d, d+tail_d), max(d, d+tail_d))


def disk_count():
    q = F(797, 16)
    rows = []
    total = 0
    for n in range(50):
        x = F(max(n, 1))
        s, _ = bessel_normalized(n, x)
        last = sign(s)
        assert last == 1
        zeros = 0
        signs = [last]
        points = [str(x)]
        while x < q:
            x = min(x+2, q)
            s, _ = bessel_normalized(n, x)
            now = sign(s)
            zeros += now != last
            last = now
            signs.append(now)
            points.append(str(x))
        s, d = bessel_normalized(n, q)
        # All endpoint values and derivatives are proved nonzero.
        ns = zeros + (sign(s)*sign(d) < 0)
        total += (1 if n == 0 else 2)*ns
        rows.append({'n': n, 'dirichlet_zeros': zeros,
                     'neumann_count_including_zero_if_n0': ns,
                     'sample_points': points, 'sample_signs': signs,
                     'endpoint_S': [str(v) for v in rounded(s, 256)],
                     'endpoint_D': [str(v) for v in rounded(d, 256)]})
    return total, rows


def step(u, v, c, h, n, energy, order, bits):
    """Propagate y=(u,u'/80) with interval Taylor coefficients and Cauchy tails."""
    kappa = F(80)
    rad = F(1, 40)
    rho = h/rad
    assert 0 < rho < 1 and c > rad
    # On the complex disc |r-c|<=rad, ||A(r)||_infinity <= M.
    amin = c-rad
    bound = max(kappa, (F(n*n)/(amin*amin)+energy)/kappa+1/amin)
    # exp(bound*rad) < 3^ceil(bound*rad), since e<3.
    growth = 3**ceil(bound*rad)
    tail = maxnorm(u, v)*growth*rho**(order+1)/(1-rho)
    b = [u, rounded(scale(h*kappa, v), bits)]
    zero = (F(0), F(0))
    # b_j = h^j u^(j)(c)/j!, determined by the exact polynomial ODE.
    for j in range(order):
        t = scale(c*h*(j+1)*(2*j+1), b[j+1])
        t = plus(t, scale(h*h*(j*j+energy*c*c-n*n), b[j]))
        if j >= 1:
            t = plus(t, scale(2*energy*c*h**3, b[j-1]))
        if j >= 2:
            t = plus(t, scale(energy*h**4, b[j-2]))
        b.append(rounded(scale(-1/(c*c*(j+2)*(j+1)), t), bits))
    unew, vnew = zero, zero
    for j in range(order+1):
        unew = plus(unew, b[j])
        vnew = plus(vnew, scale(F(j+1)/(h*kappa), b[j+1]))
    err = (-tail, tail)
    return rounded(plus(unew, err), bits), rounded(plus(vnew, err), bits), tail


def annulus_count(steps, order, bits):
    a, energy = F(867, 1280), F(6400)
    h = (1-a)/steps
    # Transformed zeros have spacing >= pi/sqrt(Qmax); pi>3 suffices.
    assert (energy+1/(4*a*a))*h*h < 9
    rows, total = [], 0
    for n in range(81):
        u, v = (F(1), F(1)), (F(0), F(0))
        last, zeros = 1, 0
        signs = [last]
        largest_width = F(0)
        largest_tail = F(0)
        for j in range(steps):
            c = a+j*h
            u, v, tail = step(u, v, c, h, n, energy, order, bits)
            now = sign(u)
            zeros += now != last
            last = now
            signs.append(now)
            largest_width = max(largest_width, u[1]-u[0], v[1]-v[0])
            largest_tail = max(largest_tail, tail)
        total += (1 if n == 0 else 2)*zeros
        rows.append({'n': n, 'count': zeros, 'sample_signs': signs,
                     'endpoint_u': [str(x) for x in u],
                     'endpoint_scaled_derivative': [str(x) for x in v],
                     'max_state_width_upper': str(largest_width),
                     'max_local_tail_upper': str(largest_tail)})
        if n % 10 == 0:
            print(f'Validated annulus angular orders through {n}', flush=True)
    return total, rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', required=True)
    parser.add_argument('--steps', type=int, default=128)
    parser.add_argument('--order', type=int, default=64)
    parser.add_argument('--bits', type=int, default=256)
    args = parser.parse_args()
    assert args.steps > 0 and args.order >= 4 and args.bits >= 128
    started = time.monotonic()
    nd, disk = disk_count()
    print(f'Exact disk count: {nd}', flush=True)
    na, annulus = annulus_count(args.steps, args.order, args.bits)
    budget = F(24375, 16)
    assert nd+na <= budget.numerator//budget.denominator
    receipt = {
        'status': 'rational continuum certificate passed',
        'scope': 'one fixed energy 6400, 64 circular holes; no all-rank or all-domain theorem',
        'm': 64, 'energy': 6400, 'R': '13/20', 'hole_radius': '7/256',
        'disk_radius': '797/1280', 'annulus_inner_radius': '867/1280',
        'disk_neumann_count': nd, 'annulus_inner_N_outer_D_count': na,
        'total_upper_count': nd+na, 'area_budget': str(budget),
        'integer_budget': budget.numerator//budget.denominator,
        'integer_slack': budget.numerator//budget.denominator-nd-na,
        'conventions': 'inclusive <= energy, angular order 0 once and positive orders twice; disk zero included',
        'parameters': {'disk_series_terms': 160, 'disk_sample_step': 2,
                       'annulus_steps': args.steps, 'annulus_Taylor_order': args.order,
                       'annulus_rounding_bits': args.bits, 'complex_disc_radius': '1/40',
                       'state': '(u,u_prime/80)'},
        'disk_channels': disk, 'annulus_channels': annulus,
        'elapsed_seconds': time.monotonic()-started,
        'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'limits': ['Uses analytic band gap and form bracketing in the prior investigation.',
                   'Exact arithmetic implementation is not a formal proof-assistant certificate.',
                   'Asymptotic and arbitrary-geometry statements are separate.']}
    Path(args.output).write_text(json.dumps(receipt, indent=2)+'\n')
    print(json.dumps({key: receipt[key] for key in ['status', 'disk_neumann_count',
          'annulus_inner_N_outer_D_count', 'total_upper_count', 'integer_slack', 'elapsed_seconds']}, indent=2))


if __name__ == '__main__':
    main()
