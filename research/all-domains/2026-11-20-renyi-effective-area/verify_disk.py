"""Exact rank-three disk effective area at order 2/5, using 32 radial shells."""

from fractions import Fraction as Q
from math import factorial


def bessel(order, x):
    """Consecutive alternating series enclosures at an exact rational x in [0,4]."""
    assert 0 <= x <= 4
    term = (x / 2)**order / factorial(order)
    total = term
    for j in range(1, 26):
        previous = total
        term *= -x**2 / (4*j*(order + j))
        total += term
    return total, previous


def uncertain_bessel(order, radius, zero):
    if order == -1:
        low, high = uncertain_bessel(1, radius, zero)
        return -high, -low
    a, b = zero
    low, high = bessel(order, radius * (a + b) / 2)
    # |J_m'| <= 1 by the cosine integral for integer order m.
    error = radius * (b - a) / 2
    return low - error, high + error


def product(x, y):
    endpoints = [a*b for a in x for b in y]
    return min(endpoints), max(endpoints)


def square(x):
    a, b = x
    return (0 if a <= 0 <= b else min(a*a, b*b)), max(a*a, b*b)


def radial_integral(order, zero, r):
    # Integral from 0 to r of s J_order(zero*s)^2 / J_{order+1}(zero)^2 ds.
    center = square(uncertain_bessel(order, r, zero))
    cross = product(uncertain_bessel(order-1, r, zero),
                    uncertain_bessel(order+1, r, zero))
    denom = square(uncertain_bessel(order+1, Q(1), zero))
    assert denom[0] > 0
    return (r*r * max(0, center[0] - cross[1]) / (2*denom[1]),
            r*r * (center[1] - cross[0]) / (2*denom[0]))


def fifth_root_upper(value):
    assert 0 <= value <= 1
    lo, hi = Q(0), Q(1)
    for _ in range(31):
        mid = (lo + hi) / 2
        if mid**5 >= value:
            hi = mid
        else:
            lo = mid
    return hi


def main():
    zeros = [(Q("2.4048255"), Q("2.4048256")),
             (Q("3.8317059"), Q("3.8317060"))]
    for order in range(3):
        wanted = [zeros[order]] if order <= 1 else []
        grid = sorted({Q(1), Q(2), Q(3), Q(4)} |
                      {x for interval in wanted for x in interval})
        signs = []
        for x in grid:
            lo, hi = bessel(order, x)
            assert lo > 0 or hi < 0
            signs.append(1 if lo > 0 else -1)
        changes = [(a, b) for a, b, s, t in zip(grid, grid[1:], signs, signs[1:])
                   if s != t]
        assert signs[0] == 1 and changes == wanted

    previous_mass_lower = Q(0)
    renyi_sum = Q(0)
    for index in range(1, 33):
        a, b = Q(index-1, 32), Q(index, 32)
        ground = radial_integral(0, zeros[0], b)
        doublet = radial_integral(1, zeros[1], b)
        mass_upper = Q(2, 3) * (ground[1] + 2*doublet[1]) - previous_mass_lower
        previous_mass_lower = Q(2, 3) * (ground[0] + 2*doublet[0])
        area_fraction = b*b - a*a
        renyi_sum += fifth_root_upper(area_fraction**3 * mass_upper**2)

    # [E*a_(2/5)/(12*pi)]^3 <= (beta_upper^2/12)^3 * renyi_sum^5.
    assert (zeros[1][1]**2 / 12)**3 * renyi_sum**5 < Q(999, 1000)**3
    assert 5**18 * 9**18 < 3**11 * 23**18
    print("Verified full rank-three unit disk: E*a_(2/5)/(12*pi) < 999/1000.")
    print("Verified the rank-one trial at order 7/18.")


if __name__ == "__main__":
    main()
