"""Exact rational certificate for the two-hole rank-three estimate.

Run from the workspace with ``python3 results/two_hole_certificate.py``.
Only integer arithmetic and fractions.Fraction are used.  The mathematical
interpretation of each assertion is in two_hole_round2.md.  This checks the
explicit numerical inequalities; it is not an invocation of OSVerify.
"""

from fractions import Fraction as F
from math import factorial
import json


def bessel_partial(order, x, last):
    """Partial sum of J_order(x), with terms k=0,...,last."""
    return sum(
        (-1) ** k * (x / 2) ** (2 * k + order)
        / (factorial(k) * factorial(k + order))
        for k in range(last + 1)
    )


def bessel_point_bounds(order, x, even_last=12):
    """Adjacent alternating sums; the tail terms decrease in magnitude."""
    assert x >= 0 and even_last % 2 == 0
    assert x * x / 4 < (even_last + 1) * (even_last + order + 1)
    return (
        bessel_partial(order, x, even_last + 1),
        bessel_partial(order, x, even_last),
    )


def bessel_interval_bounds(order, low, high, last=12):
    """Bound the finite polynomial termwise and enclose its entire tail."""
    assert 0 <= low <= high
    assert high * high / 4 < (last + 1) * (last + order + 1)
    lower = F(0)
    upper = F(0)
    for k in range(last + 1):
        denominator = factorial(k) * factorial(k + order)
        a = (low / 2) ** (2 * k + order) / denominator
        b = (high / 2) ** (2 * k + order) / denominator
        if k % 2:
            lower -= b
            upper -= a
        else:
            lower += a
            upper += b
    error = (high / 2) ** (2 * (last + 1) + order) / (
        factorial(last + 1) * factorial(last + 1 + order)
    )
    return lower - error, upper + error


def arctan_bounds(x, even_last=10):
    assert 0 < x < 1 and even_last % 2 == 0
    upper = sum((-1) ** k * x ** (2 * k + 1) / (2 * k + 1)
                for k in range(even_last + 1))
    lower = upper - x ** (2 * even_last + 3) / (2 * even_last + 3)
    return lower, upper


def log_upper(x, last=6):
    """atanh series, with a positive geometric majorant of its tail."""
    assert x > 1
    y = (x - 1) / (x + 1)
    finite = 2 * sum(y ** (2 * k + 1) / (2 * k + 1)
                     for k in range(last + 1))
    remainder = 2 * y ** (2 * last + 3) / (
        (2 * last + 3) * (1 - y * y)
    )
    return finite + remainder


def main():
    # Machin's identity: pi=16 arctan(1/5)-4 arctan(1/239).
    a5, b5 = arctan_bounds(F(1, 5))
    a239, b239 = arctan_bounds(F(1, 239))
    pi_low = F(157, 50)
    pi_high = F(22, 7)
    assert pi_low < 16 * a5 - 4 * b239
    assert 16 * b5 - 4 * a239 < pi_high

    # A sign change of J_1 isolates the unique J_1 zero below 4.
    j_low = F(38317, 10000)
    j_high = F(19159, 5000)
    assert bessel_point_bounds(1, j_low)[0] > 0
    assert bessel_point_bounds(1, j_high)[1] < 0
    assert 0 < j_low < j_high < 4

    # Closed radius-squared interval, containing the requested s=3/20.
    s_low = F(299, 2000)
    s_high = F(301, 2000)
    assert 0 < s_low < F(3, 20) < s_high < F(1, 4)
    energy_low = 12 / (1 - 2 * s_low)
    energy_high = 12 / (1 - 2 * s_high)
    assert energy_low > 16
    assert energy_high < 2 * pi_low ** 2
    assert j_high ** 2 < 15
    assert energy_high - j_low ** 2 < F(5, 2)
    # Hole spectra are above E throughout this interval.
    assert s_high * energy_high < pi_low ** 2 / 2

    assert bessel_interval_bounds(1, j_low / 2, j_high / 2)[0] > F(4, 7)
    j2_low, j2_high = bessel_interval_bounds(2, j_low, j_high)
    assert 0 < j2_low <= j2_high < F(41, 100)

    # With q=j^2 s/4, J_0(j sqrt(s)) >= 1-q+q^2/4-q^3/36.
    q_low = j_low ** 2 * s_low / 4
    q_high = j_high ** 2 * s_high / 4
    assert 0 < q_low <= q_high < 1
    j0_lower = 1 - q_high + q_low ** 2 / 4 - q_high ** 3 / 36
    assert j0_lower > F(1, 2)

    coefficient_lower = (4 / pi_high) * (F(4, 7) * F(1, 2) / F(41, 100)) ** 2
    assert coefficient_lower == F(560000, 906059)
    assert coefficient_lower > F(3, 5)

    # a0=(4pi)^-1 log(9/(25s)); its maximum is attained at s_low.
    assert F(9, 25) / s_low == F(720, 299)
    assert log_upper(F(720, 299)) < F(879, 1000)
    assert F(879, 1000) / (4 * pi_low) < F(7, 100)

    # All high disk eigenvalues are at least 2 pi^2; nu/(nu-E)<8.
    assert 2 * pi_low ** 2 / (2 * pi_low ** 2 - energy_high) < 8
    assert F(3, 5) / 15 == F(1, 25)
    assert 8 * (F(7, 100) - F(1, 25)) == F(6, 25)
    assert F(3, 5) / F(5, 2) == F(6, 25)

    print(json.dumps({
        "status": "all exact rational inequalities passed",
        "radius_squared_interval": [str(s_low), str(s_high)],
        "j_interval": [str(j_low), str(j_high)],
        "pi_bounds": [str(pi_low), str(pi_high)],
        "coupling_squared_lower_bound": str(coefficient_lower),
        "zero_green_energy_upper_bound": "7/100",
        "positive_high_energy_upper_bound": "6/25",
        "negative_low_energy_magnitude_lower_bound": "6/25",
        "conclusion": "strict rank-three Polya for the stated symmetric family",
    }, indent=2))


if __name__ == "__main__":
    main()
