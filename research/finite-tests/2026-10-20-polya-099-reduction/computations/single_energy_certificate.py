#!/usr/bin/env python3
"""Exact 9-mode continuum count certificate; Python standard library only.

P = (0,1)^2 minus [1/5,4/5]^2. Certifies N_P(55) <= 1.
A barrier of height 50 on the hole gives a lower spectral comparison.
The first 3 x 3 box sine modes are kept; every omitted mode has energy
at least 17*pi^2. The Schur-tail charge is 2500/(17*pi^2 - 55).

All transcendental enclosures and inertia signs use rational arithmetic.
The script writes only its requested JSON output, never build/cache files.
This checks one fixed energy, not all ranks or the universal 0.99 theorem.
"""
from fractions import Fraction as F
from math import factorial
import argparse
import json


def add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def neg(a):
    return (-a[1], -a[0])


def sub(a, b):
    return add(a, neg(b))


def mul(a, b):
    v = [x*y for x in a for y in b]
    return (min(v), max(v))


def div(a, b):
    assert b[0] > 0 or b[1] < 0
    return mul(a, (1/b[1], 1/b[0]))


def scalar(q):
    q = F(q)
    return (q, q)


def dyadic_enclosure(a, bits=128):
    """Outward rounding controls denominator growth without losing rigor."""
    scale = 2**bits
    lower = (a[0]*scale).numerator//(a[0]*scale).denominator
    x = a[1]*scale
    upper = -((-x.numerator)//x.denominator)
    return (F(lower,scale),F(upper,scale))


def atan_reciprocal(n, terms):
    x = F(1, n)
    s = sum(((-1)**j * x**(2*j+1)/F(2*j+1)
             for j in range(terms)), F(0))
    t = s + (-1)**terms*x**(2*terms+1)/F(2*terms+1)
    return (min(s, t), max(s, t))


# Machin's identity pi = 16 atan(1/5) - 4 atan(1/239).
PI = dyadic_enclosure(sub(mul(scalar(16), atan_reciprocal(5, 40)),
                         mul(scalar(4), atan_reciprocal(239, 12))),192)
PI2 = mul(PI, PI)


def sin_pi_multiple(r):
    # Reduce the exact rational multiple modulo 2, so |r*pi| <= pi.
    r = F(r)
    r -= 2*((r+1)//2)
    mid = (PI[0]+PI[1])/2
    x = r*mid
    terms = 32
    s = sum(((-1)**j*x**(2*j+1)/F(factorial(2*j+1))
             for j in range(terms)), F(0))
    # Alternating remainder is valid after the first term for |x|<=pi.
    error = abs(x)**(2*terms+1)/F(factorial(2*terms+1))
    error += abs(r)*(PI[1]-PI[0])/2  # sin is 1-Lipschitz.
    return dyadic_enclosure((s-error, s+error))


def cosine_integral(k):
    # Integral of cos(k*pi*x), x in [1/5,4/5].
    if k == 0:
        return scalar(F(3,5))
    numerator = sub(sin_pi_multiple(F(4*k,5)),
                    sin_pi_multiple(F(k,5)))
    return dyadic_enclosure(div(numerator, mul(scalar(k), PI)))


def sine_product_integral(m, n):
    return mul(scalar(F(1,2)),
               sub(cosine_integral(m-n), cosine_integral(m+n)))


def ceil_fraction(x):
    return -((-x.numerator)//x.denominator)


def determinant(a):
    """Exact fraction-free Bareiss elimination; all leading pivots nonzero."""
    b = [row[:] for row in a]
    last = 1
    for k in range(len(b)-1):
        pivot = b[k][k]
        assert pivot != 0
        for i in range(k+1,len(b)):
            for j in range(k+1,len(b)):
                z = b[i][j]*pivot-b[i][k]*b[k][j]
                assert z % last == 0
                b[i][j] = z//last
        for i in range(k+1,len(b)):
            b[i][k] = 0
        last = pivot
    return b[-1][-1]


def run():
    modes = [(m,n) for m in range(1,4) for n in range(1,4)]
    dim = len(modes)
    denominator = 2**40
    integrals = {(m,n):sine_product_integral(m,n)
                 for m in range(1,4) for n in range(1,4)}
    aints = []
    for m,n in modes:
        row = []
        for p,q in modes:
            entry = mul(scalar(200),
                        mul(integrals[m,p], integrals[n,q]))
            if (m,n)==(p,q):
                entry = add(entry, mul(scalar(m*m+n*n), PI2))
            row.append(entry)
        aints.append(row)
    matrix = []
    max_entry_error = F(0)
    for row in aints:
        out = []
        for lo,hi in row:
            mid = (lo+hi)/2
            z = (mid*denominator+F(1,2)).numerator//(mid*denominator+F(1,2)).denominator
            err = max(abs(F(z,denominator)-lo),abs(F(z,denominator)-hi))
            max_entry_error = max(max_entry_error,err)
            assert err <= F(1,denominator)
            out.append(z)
        matrix.append(out)
    assert matrix == list(map(list,zip(*matrix)))
    # ||A-S|| <= dimension * maximum entrywise error <= 9/2^40.
    error_numerator = dim
    lambda_tail_lower = 17*PI2[0]
    assert lambda_tail_lower > 55
    delta_upper = F(2500)/(lambda_tail_lower-55)
    delta_numerator = ceil_fraction(delta_upper*denominator)
    shift_numerator = 55*denominator+delta_numerator+error_numerator
    test_matrix = [[matrix[i][j]-(shift_numerator if i==j else 0)
                    for j in range(dim)] for i in range(dim)]
    minors = [1] + [determinant([row[:k] for row in test_matrix[:k]])
                    for k in range(1,dim+1)]
    assert all(x != 0 for x in minors)
    pivot_signs = [1 if minors[j]*minors[j+1] > 0 else -1
                   for j in range(dim)]
    negative_index = pivot_signs.count(-1)
    assert negative_index == 1
    beta = F(99,100)
    # At E=55 the outer unit square has exactly three modes.
    assert 5*PI2[1] < 55 < 8*PI2[0]
    # The full ring needs the sharper bound <=2 for beta=.99.
    area = F(16,25)
    assert 2*4*PI[1]*beta < 55*area < 3*4*PI[0]*beta
    # One inertia also prunes every open P between the six-cell core
    # and the 16-cell ring. Includes 2^10 distinct five-by-five masks.
    core_area = F(6,25)
    assert 4*PI[1]*beta*negative_index < 55*core_area
    return {
        'status':'exact rational certificate passed',
        'claim':'N_P(55) <= 1 for P=(0,1)^2 \\ [1/5,4/5]^2',
        'spectral_scope':'one fixed energy, no all-rank or universal theorem',
        'energy':55,'barrier_height':50,'sine_modes':modes,
        'matrix_dimension':dim,'matrix_common_denominator':denominator,
        'matrix_integer_numerators':matrix,
        'entry_error_bound':f'1/{denominator}',
        'operator_error_bound':f'{error_numerator}/{denominator}',
        'tail_charge_upper':f'{delta_numerator}/{denominator}',
        'shift_integer_numerator':shift_numerator,
        'leading_principal_minors':[str(x) for x in minors],
        'ldl_pivot_signs':pivot_signs,
        'negative_index':negative_index,
        'outer_square_count':3,
        'ring_area':'16/25',
        'required_count_bound_for_beta_099':2,
        'pruned_core_area':'6/25',
        'pruned_five_by_five_masks':1024,
        'pruning_claim':'N_D(55) <= 55 |D|/(4*pi*(99/100)) for every open D with P_core subset D subset P',
        'core_description':'leftmost column of five 1/5-square cells, plus bottom-row second cell; interior of their closed union',
        'pi_enclosure_width_less_than':'1e-50',
    }


if __name__ == '__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--output',required=True)
    args=parser.parse_args()
    assert PI[1]-PI[0] < F(1,10**50)
    receipt=run()
    with open(args.output,'w') as f:
        json.dump(receipt,f,indent=2)
        f.write('\n')
    print(json.dumps({key:receipt[key] for key in [
        'status','matrix_dimension','negative_index','outer_square_count',
        'required_count_bound_for_beta_099','pruned_five_by_five_masks']},indent=2))
