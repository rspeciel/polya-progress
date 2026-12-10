#!/usr/bin/env python3
"""Exact 18-mode proof that lambda_1((-1,1)^2 \ R) > 81/10.

R=[1/10,21/50] x [-23/100,23/100]. Standard library only.
The proof uses the hard-hole constraint, not a floating eigenvalue or
a soft potential. All transcendental bounds and matrix signs are rational.
Writes only the requested JSON output; no prior file is imported or edited.
"""
from fractions import Fraction as F
from math import factorial
import argparse
import json


def scalar(x):
    x = F(x)
    return x, x


def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def sub(a, b):
    return a[0]-b[1], a[1]-b[0]


def mul(a, b):
    p = [x*y for x in a for y in b]
    return min(p), max(p)


def div(a, b):
    assert b[0] > 0 or b[1] < 0
    return mul(a, (1/b[1], 1/b[0]))


def dyadic(a, bits=128):
    scale = 2**bits
    x, y = a[0]*scale, a[1]*scale
    return F(x.numerator//x.denominator, scale), F(-((-y.numerator)//y.denominator), scale)


def atan_reciprocal(n, terms):
    x = F(1, n)
    a = sum(((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(terms)), F(0))
    b = a+(-1)**terms*x**(2*terms+1)/F(2*terms+1)
    return min(a, b), max(a, b)


PI = dyadic(sub(mul(scalar(16), atan_reciprocal(5, 40)),
                mul(scalar(4), atan_reciprocal(239, 12))), 192)
PI2 = mul(PI, PI)


def sin_pi_multiple(r):
    r = F(r)
    r -= 2*((r+1)//2)
    x = r*(PI[0]+PI[1])/2
    terms = 32
    a = sum(((-1)**j*x**(2*j+1)/F(factorial(2*j+1)) for j in range(terms)), F(0))
    error = abs(x)**(2*terms+1)/F(factorial(2*terms+1))
    error += abs(r)*(PI[1]-PI[0])/2
    return dyadic((a-error, a+error))


def cosine_integral(k, a, b):
    if k == 0:
        return scalar(b-a)
    numerator = sub(sin_pi_multiple(F(k)*(b+1)/2),
                    sin_pi_multiple(F(k)*(a+1)/2))
    return dyadic(div(mul(scalar(2), numerator), mul(scalar(k), PI)))


def sine_product_integral(m, n, a, b):
    return dyadic(mul(scalar(F(1, 2)),
                       sub(cosine_integral(m-n, a, b),
                           cosine_integral(m+n, a, b))))


def leading_minors(a):
    """One exact fraction-free Bareiss pass, no row interchanges."""
    b = [row[:] for row in a]
    previous = 1
    minors = [1]
    for k in range(len(b)):
        pivot = b[k][k]
        assert pivot > 0
        minors.append(pivot)
        if k == len(b)-1:
            break
        for i in range(k+1, len(b)):
            for j in range(k+1, len(b)):
                numerator = b[i][j]*pivot-b[i][k]*b[k][j]
                assert numerator % previous == 0
                b[i][j] = numerator//previous
        for i in range(k+1, len(b)):
            b[i][k] = 0
        previous = pivot
    return minors


def run():
    energy = F(81, 10)
    modes = [(m, n) for m in range(1, 7) for n in (1, 3, 5)]
    dim = len(modes)
    denominator = 2**40
    assert F(25, 2)*PI2[0] > 123
    assert F(5, 4)*PI2[0] > energy
    x = {(m, n): sine_product_integral(m, n, F(1, 10), F(21, 50))
         for m in range(1, 7) for n in range(1, 7)}
    y = {(m, n): sine_product_integral(m, n, F(-23, 100), F(23, 100))
         for m in (1, 3, 5) for n in (1, 3, 5)}
    matrix = []
    for m, n in modes:
        row = []
        for p, q in modes:
            a = mul(scalar(123-energy), mul(x[m, p], y[n, q]))
            if (m, n) == (p, q):
                a = add(a, sub(mul(scalar(F(m*m+n*n, 4)), PI2), scalar(energy)))
            mid = (a[0]+a[1])/2
            z = mid*denominator+F(1, 2)
            z = z.numerator//z.denominator
            assert max(abs(F(z, denominator)-a[0]), abs(F(z, denominator)-a[1])) <= F(1, denominator)
            row.append(z)
        matrix.append(row)
    assert matrix == list(map(list, zip(*matrix)))
    # Exact A >= rounded_matrix - dimension/denominator * I.
    test = [[matrix[i][j]-(dim if i == j else 0)
             for j in range(dim)] for i in range(dim)]
    minors = leading_minors(test)
    # All auxiliary constants used in the theorem.
    assert F(21, 50)**2+F(23, 100)**2 < F(12, 25)**2
    j0_lower = sum(((-1)**k*F(23, 16)**k/F(factorial(k)**2) for k in range(6)), F(0))
    assert j0_lower > 0
    constant = F(50301, 12500)
    outer_small = F(23, 4)*F(337, 481)
    outer_large = F(23, 4)*F(54, 77)
    central = energy*F(621, 1250)
    assert outer_small > constant and outer_large > constant and central == constant > 4
    return {
        'status': 'exact rational certificate passed',
        'claim': 'lambda_1((-1,1)^2 \\ ([1/10,21/50] x [-23/100,23/100])) > 81/10',
        'proof': 'hard-hole constraint and lower tail energy, exact positive matrix',
        'matrix_dimension': dim,
        'modes': modes,
        'energy': str(energy),
        'tail_energy_strict_lower_bound': '123',
        'exact_tail_energy': '25*pi^2/2',
        'odd_y_sector_lower_energy': '5*pi^2/4',
        'matrix_common_denominator': denominator,
        'matrix_integer_numerators_before_error_shift': matrix,
        'error_shift_integer_numerator': dim,
        'leading_principal_minors_after_error_shift': [str(x) for x in minors],
        'ldl_pivot_signs': [1]*dim,
        'pi_lower': str(PI[0]),
        'pi_upper': str(PI[1]),
        'j01_squared_strict_lower_bound': '23/4',
        'J0_lower_at_sqrt_23_over_4': str(j0_lower),
        'ground_product_constant': str(constant),
        'small_radius_product_lower': str(outer_small),
        'large_radius_product_lower': str(outer_large),
        'central_radius_product_lower': str(central),
        'scope': 'auxiliary spectral gap and two-hole low-energy theorem; no all-energy theorem',
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    receipt = run()
    with open(args.output, 'w') as f:
        json.dump(receipt, f, indent=2)
        f.write('\n')
    print(json.dumps({k: receipt[k] for k in ['status', 'matrix_dimension', 'claim', 'ground_product_constant']}, indent=2))
