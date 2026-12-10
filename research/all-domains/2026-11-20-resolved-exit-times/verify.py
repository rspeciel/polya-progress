"""Exact scalar comparisons for the joint exit law and gamma shape 5/2."""

from fractions import Fraction as Q
from math import factorial


def exp_minus(degree, x):
    """For x >= 0, odd degrees give lower bounds and even degrees upper bounds."""
    return sum((-x) ** j / factorial(j) for j in range(degree + 1))


def check_kernel(h, earliest_time, coefficient, use_disk):
    log_two_upper = Q(69315, 100000)
    # log 2 = 2 atanh(1/3). Bound all terms from the fifth power-index
    # j=5 onward by their first denominator and a geometric series.
    x = Q(1, 3)
    log_two = 2 * sum(x ** (2*j + 1) / (2*j + 1) for j in range(5))
    log_two += 2 * x**11 / (11 * (1 - x*x))
    assert log_two < log_two_upper

    def optical_ratio(u):
        return (h - u) / (1 - h)

    def base_kernel(u):
        q = optical_ratio(u)
        return exp_minus(9, q * log_two_upper) / ((1 + q) * (1 - u))

    def extra_kernel(u):
        return optical_ratio(u) / (50 * (1 - u)) if use_disk else 0

    at_zero = coefficient * (base_kernel(Q(0)) + extra_kernel(Q(0)))
    assert at_zero > 2 / earliest_time

    # The true base kernel is convex; use midpoints. The extra kernel
    # is decreasing; use right endpoints.
    panels = 64 if use_disk else 16
    total = 0
    for j in range(panels):
        mid = h * (2*j + 1) / (2*panels)
        right = h * (j + 1) / panels
        total += base_kernel(mid) + extra_kernel(right)
    assert coefficient * h * total / panels > 2 * log_two_upper


def check_shape():
    a, cutoff = Q(1, 2), Q(14, 5)
    b, coefficient = Q(527, 1000), Q(33, 10)
    x = b * cutoff
    exp_upper = exp_minus(8, -x) + x**9 / factorial(9) / (1 - x/10)
    assert exp_upper < (1 + cutoff)**2 / coefficient
    c = [(-b)**j / factorial(j) for j in range(9)]
    value = -sum(c[j] * cutoff**j / (j - a) for j in range(1, 9))
    value -= sum(c[j] * cutoff**(j+1) / (j+1-a) for j in range(9))
    value += 1/a - coefficient * sum(
        (-1)**j * cutoff**(-j-1) / (1+a+j) for j in range(5)
    )
    assert value > Q(1, 200)
    print(f"Shape 5/2 normalized integral lower bound: {value} > 1/200")


def check_disk_gain():
    q = Q(9, 16)
    gain = 0
    for j in range(40, 180):
        left, right = Q(j, 200), Q(j+1, 200)
        old_upper = max(0, 1 - 2 * exp_minus(9, right))
        disk_lower = exp_minus(41, Q(3, 2) / left)
        gain += (right - left) * exp_minus(9, q * right) * max(
            0, disk_lower - old_upper
        )
    assert gain > Q(1, 50)


if __name__ == "__main__":
    check_kernel(Q(29, 50), Q(19, 5), Q(33, 10), False)
    check_shape()
    check_disk_gain()
    check_kernel(Q(9, 25), Q(1), Q(9, 2), True)
    print("Verified both heat comparisons and the disk-survival improvement.")
