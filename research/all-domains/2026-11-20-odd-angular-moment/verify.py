"""Exact inequalities for the third angular moment obstruction."""

from fractions import Fraction as F
from pathlib import Path
import runpy
import sys

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parents[1]
five = runpy.run_path(str(here / '2026-11-20-angular-doublet-test' / 'verify.py'))
# These established checks bound x1, x6, x7 and the comparison disk at the same time.
five['main']()
six = runpy.run_path(str(here / '2026-11-19-six-sector-eigenvalue' / 'verify.py'))
six['main']()
exp = five['exponential']
check = five['check']


def exp_lower(x):
    # The exact lower bound zero suffices for large nonnegative exponents.
    return exp(x)[0] if x <= 15 else F(0)


def main():
    c = F('3.14159') * F('2.40482')**2
    x, h, small = F('37.7'), F('23.975'), F('22.3')
    t, gamma, B = F('0.0435'), F('0.98'), F('0.08')
    energy = F(4,5)*(c/(F(5,6)-c/x)-x)
    check(energy > (1-2*F(3,8)**2)*(x-small), 'first moment bound')
    # P(a) bounds the Schur loss for b<=B. Use monotone term enclosures.
    for i in range(375):
        left, right = F(i,1000), F(i+1,1000)
        upper = gamma-1+B*B+2*B*right+(3-4*gamma)*left**2+4*gamma*right**4
        check(upper < 0, 'Schur constants')
    check(2*exp(t*(x-h)+1)[1] < t*(x-h), 'decreasing heat lower sum')
    beta = 3*t*(x-h)
    # The positive branch increases, the negative branch decreases.
    # For z>=gamma the positive branch alone is at least its value at gamma.
    pair = F('0.3175')
    check(exp_lower(beta/(2*gamma)) > pair, 'single surviving branch')
    for i in range(980):
        left, right = F(i,1000), F(i+1,1000)
        total = exp_lower(beta/(gamma+left))
        if right < gamma:
            total += exp_lower(beta/(gamma-right))
        check(total > pair, 'paired heat bound')
    lower = exp(t*h)[0]+(2+pair)*exp(t*x)[0]+exp(t*139)[0]+exp(t*169)[0]
    check(lower > F('0.8050') and F('0.8050') > F('0.80467'), 'heat gap')
    # Third-order cyclic symmetry controls the sole off-diagonal coefficient.
    c3cap = (x-small)/(F(4,5)*(3*c-x))-1
    check(0 < c3cap < F('0.15') and 1-F('0.15')**2 > F(39,40), 'threefold restriction')
    # If no cubic-aligned sector is one percent below its mean mass,
    # the same disjoint-support bound holds with the factor 0.99.
    K = F(4,5)*(3*c-x)
    gain = F('0.99')*F('1.08')*K
    h2, a2, b2, gamma2 = map(F, ('23.33', '0.183', '0.158', '0.935'))
    check(gain > x-h2 and gain/(x-small) > 1-2*a2*a2, 'sector head and first moment')
    check((x-small)/(F('0.99')*K)-1 < b2, 'sector third moment')
    poly = gamma2-1+b2*b2+2*b2*a2+(3-4*gamma2)*a2*a2+4*gamma2*a2**4
    check(poly < 0 and 2*b2+2*(3-4*gamma2)*a2 > 0, 'sector Schur polynomial')
    beta2 = 3*t*(x-h2)
    check(beta2 > 2*gamma2, 'uniform minimum of paired exponential sum')
    heat2 = exp(t*h2)[0]+(2+2*exp(beta2/gamma2)[0])*exp(t*x)[0]
    heat2 += exp(t*139)[0]+exp(t*169)[0]
    check(heat2 > F('0.8056'), 'sector heat exclusion')
    check(F(3,2)*F('0.01')*F('1.08')/6 == F('0.0027'), 'intrinsic vector norm')
    print('PASS: b<=0.08 forces heat >0.8050, versus <0.80467 for the disk.')
    print('PASS: threefold-invariant angular mass permits b<0.15 and hence the paired cutoff.')
    print('PASS: one cubic-aligned hat is below 99% of mean mass; intrinsic vector norm >0.0027.')


if __name__ == '__main__':
    main()
