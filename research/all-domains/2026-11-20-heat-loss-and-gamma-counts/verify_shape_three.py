"""Exact checks for the fivefold heat-deficit comparison and shape-three countermodel."""

from fractions import Fraction as Q
from math import factorial


def exp_minus_taylor(argument, degree):
    """Even degrees majorize exp(-argument), odd degrees minorize it for argument >= 0."""
    term = Q(1)
    total = term
    for j in range(1, degree + 1):
        term *= -argument / j
        total += term
    return total


def main():
    start, end = Q(4), Q(41, 10)
    width = end - start
    assert width * end**2 / 2 < 1  # Yang slack from the midpoint contraction is 1.

    for index in range(300):
        left, right = Q(index, 100), Q(index + 1, 100)
        # f(t) = 2 exp(-t) sum_{j>=1} t^(2j)/(2j+1)!.
        # h(t) is the integral of exp(-tx) over [start,end].
        lower = left**2 * exp_minus_taylor(right, 49) / 3
        lower += width * exp_minus_taylor(end * right, 49)
        assert lower > Q(49, 1000)

        series = sum(right ** (2*j) / factorial(2*j + 1) for j in range(1, 6))
        # The first residual term has j=6. Later ratios are <= right^2/(14*15).
        series += right**12 / factorial(13) / (1 - right**2 / 210)
        upper = 2 * exp_minus_taylor(left, 48) * series
        upper += width * exp_minus_taylor(start * left, 48)
        assert upper < Q(6, 25)

    # For t>=3, both positive terms in t^2 f'(t) decrease, and h'(t)<0.
    assert 7 * exp_minus_taylor(Q(6), 48) + 18 * exp_minus_taylor(Q(3), 48) < 1

    t = Q(4, 5)
    # t h'(t)-h(t) >= -width*(1+start*t)*exp(-start*t).
    excess = 2 * ((1 + t) * exp_minus_taylor(2*t, 49) - 1) / t
    excess += 2 * (1 + t) * exp_minus_taylor(t, 49)
    excess -= width * (1 + start*t) * exp_minus_taylor(start*t, 48)
    assert excess > Q(1, 125)
    print("Verified Yang slack, D(T)/D(t) < 240/49 < 5, and tD'(t)-D(t) > 1/125 at t=4/5.")


if __name__ == "__main__":
    main()
