"""Exact compact-energy part of the square-junction estimate."""

from fractions import Fraction
from math import isqrt


def upper_root(numerator, denominator):
    """Upper bound for a rational square root in multiples of 1/65536."""
    scale = 65536
    scaled = numerator * scale * scale
    root = isqrt(scaled // denominator)
    return Fraction(root + (root * root * denominator != scaled), scale)


def verify():
    minimum = None
    for a in range(63, 64 * 64):
        b = a + 1
        numerator = b * 1001**2
        denominator = 64 * 1000**2
        n = isqrt(numerator // denominator)
        square_count = sum(
            1 + isqrt((numerator - denominator * j * j) // denominator)
            for j in range(n + 1)
        )
        strip_sum = sum(
            upper_root(numerator - denominator * j * j, denominator)
            for j in range(1, n + 1)
        )
        budget = Fraction(10 * 333 * a, 4 * 106 * 64)
        leftover = budget - square_count - 2 * n - 9 * strip_sum - upper_root(b, 64) / 32
        if leftover <= 0:
            raise ArithmeticError((a, b, leftover))
        if minimum is None or leftover < minimum[1]:
            minimum = (a, leftover)
    print("4033 closed intervals passed")
    print("Least residual after reserving t/32", minimum)


if __name__ == "__main__":
    verify()
