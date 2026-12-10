#!/usr/bin/env python3
"""Exact parameter arithmetic for the 0.99 finite-mask reduction.

This checks reduction sizes and guards, not any universal spectral inequality.
Python standard library only. No caches or auxiliary files are produced.
"""
import argparse
from fractions import Fraction as F
import json
from math import factorial, isqrt


def atan_bounds(n, terms):
    x = F(1, n)
    s = sum(((-1)**j*x**(2*j+1)/F(2*j+1)
             for j in range(terms)), F(0))
    next_s = s+(-1)**terms*x**(2*terms+1)/F(2*terms+1)
    return min(s, next_s), max(s, next_s)


def ceil(x):
    return -((-x.numerator)//x.denominator)


def rat(x):
    return f'{x.numerator}/{x.denominator}'


def run():
    a, b = atan_bounds(5, 40), atan_bounds(239, 12)
    pi_lo, pi_hi = 16*a[0]-4*b[1], 16*a[1]-4*b[0]
    assert F(3) < pi_lo < pi_hi < F(3927, 1250)
    sqrt3_lo = F(433, 250)
    assert sqrt3_lo**2 < 3
    # At x=233/200, 2*x*cos(x)-sin(x)>0; hence x<kappa.
    # tan(x)-2x has its unique positive zero in (pi/4,pi/2).
    x = F(233, 200)
    terms = 30
    sin_mid = sum(((-1)**j*x**(2*j+1)/factorial(2*j+1)
                   for j in range(terms)), F(0))
    cos_mid = sum(((-1)**j*x**(2*j)/factorial(2*j)
                   for j in range(terms)), F(0))
    sin_err = x**(2*terms+1)/factorial(2*terms+1)
    cos_err = x**(2*terms)/factorial(2*terms)
    root_sign_lower = 2*x*(cos_mid-cos_err)-(sin_mid+sin_err)
    assert root_sign_lower > 0
    assert pi_hi/4 < x < pi_lo/2
    gamma_hi = 48/x**2
    d, q = F(1, 100), F(1, 498)
    beta = (1-d)*(1+q)/(1-q)**4
    assert beta == F(1525329877698, 1525336152025) < 1
    e_lo, e_hi = pi_lo**2/(2*q**3), pi_hi**2/(2*q**3)
    e0_lo, e0_hi = e_lo/(1-q), e_hi/(1-q)
    x2_hi = e_hi*(gamma_hi+q)/q**2
    n = isqrt(x2_hi.numerator//x2_hi.denominator)+1
    assert n*n > x2_hi
    cell_bound = ceil(F(2*(n+4)**2)/(3*sqrt3_lo))
    radius2 = 1/(2*q**3)
    j = 0
    for m in range(1, isqrt(radius2.numerator//radius2.denominator)+1):
        rem = radius2-m*m
        if rem >= 1:
            j += isqrt(rem.numerator//rem.denominator)
    assert j == 48492892
    theta = (1+beta)/2
    eps = (theta/beta-1)/4
    t = F(ceil(e0_hi*2**32), 2**32)
    assert e0_hi < t < (1+eps)*e0_lo
    assert (1+eps)*beta*t/e0_lo < theta
    order, dilation = 1024, F(1007, 1000)
    discarded = (F(2, 8192) + F(2*order, order-1)*F(1, 2**(order-1))
                 + F(2*(order-1), (order-2)*8192))
    filter_count_factor = dilation*(1+dilation**(-order))*(
        1+F(2, order*order)+F(1, 500))
    assert discarded < F(1, 2000)
    assert F(99, 100)*filter_count_factor < 1
    return {
        'status': 'exact rational parameter checks passed',
        'scope': 'finite reduction parameters only; no universal spectral certificate',
        'd': rat(d), 'q': rat(q), 'r': rat(q), 'b': rat(q),
        'detector_beta': rat(beta), 'detector_margin': rat(1-beta),
        'kappa_lower': rat(x), 'gamma_upper': rat(gamma_hi),
        'certified_inverse_hex_side': n,
        'certified_cell_count_upper': cell_bound,
        'exact_rank_cap': j,
        'guard_theta': rat(theta), 'guard_epsilon': rat(eps),
        'rational_guard_energy': rat(t),
        'fixed_filter': {
            'status': 'scalar implications verified; common-data compensation not proved',
            'order': order, 'spectral_interval': ['1/8192', '2'],
            'momentum_squared_interval': ['0', '8192'],
            'discarded_error_upper': '1/2000',
            'required_compensation_error': '3/2000',
            'total_trace_error_upper': '1/500',
            'counting_dilation': rat(dilation),
        },
        'diagnostics_not_used_for_sign_decisions': {
            'detector_beta': float(beta),
            'energy_E': float((e_lo+e_hi)/2),
            'energy_E0': float((e0_lo+e0_hi)/2),
            'guard_relative_enclosure_gap_lower': float(1/theta-1),
            'filter_discarded_error': float(discarded),
            'conditional_filter_count_factor_upper': float(filter_count_factor),
            'conditional_filter_coefficient_lower': float(1/filter_count_factor),
        },
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    receipt = run()
    with open(args.output, 'w') as f:
        json.dump(receipt, f, indent=2)
        f.write('\n')
    print(json.dumps(receipt, indent=2))
