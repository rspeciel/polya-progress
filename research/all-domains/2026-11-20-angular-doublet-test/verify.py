"""Exact rational enclosure for the five angular modes at area one."""

from fractions import Fraction as F
from math import factorial


ROOTS = [(0, '2.40482'), (1, '3.83170'), (2, '5.13562'), (0, '5.52007'),
         (3, '6.38015'), (1, '7.01558'), (4, '7.58834'), (2, '8.41724'),
         (0, '8.65372'), (5, '8.77148')]


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def bessel_sign(m, radius):
    term = total = F(1, factorial(m))
    for j in range(1, 36):
        previous = total
        term *= -radius**2 / (4*j*(m+j))
        total += term
    check(previous*total > 0, 'Bessel enclosure includes zero')
    return 1 if total > 0 else -1


def exponential(x):
    """Bounds for exp(-x) from Taylor remainder signs."""
    check(0 <= x <= 15, 'exponential argument')
    term = total = F(1)
    for j in range(1, 102):
        previous = total
        term *= -x/j
        total += term
    return total, previous


def main():
    pi_lo, pi_hi = F('3.14159'), F('3.14160')
    atan5_lo = sum(F((-1)**j, (2*j+1)*5**(2*j+1)) for j in range(6))
    atan5_hi = atan5_lo + F(1, 13*5**13)
    check(pi_lo < 16*atan5_lo-4*F(1,239), 'Machin lower bound')
    check(16*atan5_hi-4*(F(1,239)-F(1,3*239**3)) < pi_hi, 'Machin upper bound')
    roots = [(m, F(value)) for m, value in ROOTS]
    for m in range(7):
        intervals = [(r, r + F(1,1000)) for order, r in roots if order == m]
        grid = sorted(set(map(F, range(1,10))) | {x for pair in intervals for x in pair})
        signs = [bessel_sign(m, x) for x in grid]
        changes = [(a,b) for a,b,sa,sb in zip(grid,grid[1:],signs,signs[1:]) if sa != sb]
        check(signs[0] == 1 and changes == intervals, f'disk roots at order {m}')
    check(81*pi_lo > 250, 'omitted disk eigenvalues')
    c_lo = pi_lo * roots[0][1]**2
    b, h, gamma, t = F('37.7'), F('23.975'), F(39,40), F('0.0435')
    check(12*pi_hi < b and (25*b-40*c_lo)/9 < h, 'head bounds')
    S, T = h+2*b, h*h+2*b*b
    for z,r in [(139,2),(169,3)]:
        coef = 3-F(r,3)
        check(2*z > 3*b and coef*z*z-4*S*z+3*T > 0 and 2*coef*z > 4*S,
              'Yang threshold and monotonicity')
    slope = 6/gamma*exponential(t*(1+3/gamma)*(b-h))[1]
    check(slope < F('0.540'), 'head heat derivative')
    fourth = b+3*(b-h)/gamma
    lower = sum(exponential(t*x)[0] for x in [h,b,b,fourth,fourth,F(139),F(169)])
    upper = sum((1 if m == 0 else 2)*exponential(t*pi_lo*r*r)[1] for m,r in roots)
    upper += 250/(4*pi_lo)*exponential(250*t-1)[1]
    check(lower > F('0.80521') and upper < F('0.80467'), 'final heat separation')
    print('PASS: all disk modes below radius 9 and the free heat tail.')
    print('At t=0.0435 the domain heat exceeds 0.80521 and the disk heat is below 0.80467.')
    print('Five-mode Gram lower bound 39/40 implies area times lambda_3 > 37.7.')


if __name__ == '__main__':
    main()
