"""Reproduce Note 24's finite-complement tail table using only Python's library.

Run from the project folder: python3 computations/24_tail_checks.py
No files are written. Decimal Bessel series and sign-bracket bisection use
70-digit working precision. These are numerical diagnostics, not interval
certificates: rounding and Bessel-series remainders are not bounded outward.
The exact series and rigorous degeneration proofs are in Note 24.
"""

from decimal import Decimal as D, localcontext


def bessel(order, x):
    """Integer orders zero and one, from the defining power series."""
    assert order in (0, 1)
    term = D(1) if order == 0 else x / 2
    total = term
    for k in range(1, 1000):
        term *= -(x * x / 4) / (k * (k + order))
        total += term
        if abs(term) < D('1e-65'):
            return total
    raise ArithmeticError('Bessel series failed to converge')


def zeros_below(order, cutoff):
    step = D('0.2')
    left = D('0.01')
    fl = bessel(order, left)
    roots = []
    while left < cutoff:
        right = min(left + step, cutoff)
        fr = bessel(order, right)
        if fl * fr < 0:
            lo, hi, flo = left, right, fl
            for _ in range(215):
                mid = (lo + hi) / 2
                fm = bessel(order, mid)
                if flo * fm > 0:
                    lo, flo = mid, fm
                else:
                    hi = mid
            roots.append((lo + hi) / 2)
        left, fl = right, fr
    return roots


def rectangle_tail(aspect, cutoff_ratio, pi):
    ell, w = D(aspect), D(1)
    lam_without_pi = 1 / ell**2 + 1 / w**2
    threshold = D(cutoff_ratio) * lam_without_pi
    captured = D(0)
    for length, other in ((ell, w), (w, ell)):
        n = 2
        while D(n * n) / length**2 + 1 / other**2 <= threshold:
            captured += 16 * D(n * n) / (length**2 * D(n * n - 1)**2)
            n += 2
    return 1 - captured / (pi**2 * lam_without_pi)


def main():
    with localcontext() as ctx:
        ctx.prec = 70
        pi = D('3.141592653589793238462643383279502884197169399375105820974944592307816')
        alpha = zeros_below(0, D(3))[0]
        beta = zeros_below(1, alpha * 10)
        print('Numerical diagnostics; no interval certification.')
        print('R                  disk                square            aspect 100')
        for r in (3, 10, 100):
            disk = 1 - sum(
                (4 * b**2 / (b**2 - alpha**2)**2 for b in beta if b**2 <= r * alpha**2),
                D(0),
            )
            square = rectangle_tail(1, r, pi)
            thin = rectangle_tail(100, r, pi)
            print(f'{r:<4} {disk:>21.12f} {square:>21.12f} {thin:>21.12f}')
        print('j_0,1 =', f'{alpha:.30f}')
        print('high-rank limit =', f'{D(3)/4 * (1 - 64/(9*pi*pi)):.12f}')
        print('necessary mixed aspect =', f'{4/pi + (16/(pi*pi)-1).sqrt():.12f}')


if __name__ == '__main__':
    main()
