"""Certify the optimal integer shape for the one-level 99 percent test."""

from fractions import Fraction


SCALE = 10**23
STEPS = 8000


def poisson_relative_sum(k, x, upward):
    """Outward bounds for a one-sided sum relative to the mass at k.

    The upward sum includes the term at k. The downward sum excludes it.
    All ratios decrease along their respective recursions. After STEPS
    terms the next ratio is less than one, bounding the whole remainder.
    """
    lower = upper = SCALE
    total_lower = total_upper = SCALE if upward else 0
    for j in range(1, STEPS + 1):
        ratio = x / (k + j) if upward else (k - j + 1) / x
        n, d = ratio.numerator, ratio.denominator
        lower = (lower * n) // d
        upper = (upper * n + d - 1) // d
        total_lower += lower
        total_upper += upper
    next_ratio = x / (k + STEPS + 1) if upward else (k - STEPS) / x
    assert 0 < next_ratio < 1
    total_upper += (upper * next_ratio / (1 - next_ratio)).__ceil__()
    return Fraction(total_lower, SCALE), Fraction(total_upper, SCALE)


def gamma_bounds(k, v):
    """Bound the sign test and the gamma survival probability at x=k*v."""
    below_lo, below_hi = poisson_relative_sum(k, k * v, upward=False)
    above_lo, above_hi = poisson_relative_sum(k, k * v, upward=True)
    return (below_lo - k, below_hi - k,
            below_lo / (below_lo + above_hi), below_hi / (below_hi + above_lo))


def main():
    target = Fraction(99, 100)
    left, right, test = [Fraction(n, 10**9) for n in
                         (990852516, 990852518, 990852552)]
    low = gamma_bounds(116782, left)
    high = gamma_bounds(116782, right)
    assert low[0] > 0 > high[1]  # Unique maximizer between the endpoints.
    assert target - right * low[3] > Fraction(21, 10**9)
    upper_shape = gamma_bounds(116783, test)
    assert test * upper_shape[2] - target > Fraction(15, 10**9)
    print("M(116782) < 0.99 - 21/10^9; M(116783) > 0.99 + 15/10^9.")
    print("Least integer shape by the one-level test: 116784.")


if __name__ == "__main__":
    main()
