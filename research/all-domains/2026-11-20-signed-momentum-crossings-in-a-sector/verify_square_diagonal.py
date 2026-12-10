"""Certify the square's paired diagonal ray bound for integer E up to 51200."""

from fractions import Fraction
from math import isqrt


MAX_ENERGY = 51_200
SCALE = 100_000_000
PI_SQUARED_LOWER = Fraction(9869, 1000)


def round_up(numerator, denominator):
    """Return the least integer at least SCALE times a positive ratio."""
    return (SCALE * numerator + denominator - 1) // denominator


def main():
    # Machin's formula and the alternating arctangent series.
    atan_one_fifth_lower = sum(
        Fraction((-1) ** k, (2 * k + 1) * 5 ** (2 * k + 1))
        for k in range(4)
    )
    pi_lower = 16 * atan_one_fifth_lower - Fraction(4, 239)
    if pi_lower <= 0 or pi_lower**2 <= PI_SQUARED_LOWER:
        raise ArithmeticError("The rational lower bound for pi squared failed")

    # Each entry contains upward-rounded contributions at a single eigenvalue.
    increments = [0] * (MAX_ENERGY + 1)
    p = PI_SQUARED_LOWER.numerator
    q = PI_SQUARED_LOWER.denominator
    for n in range(1, isqrt(MAX_ENERGY // 2) + 1):
        # A single coherent mode, with bound n/3 + 1/(pi squared times n).
        increments[2 * n**2] += round_up(p * n**2 + 3 * q, 3 * p * n)
        for m in range(n + 1, isqrt(MAX_ENERGY - n**2) + 1):
            # Include both (m,n) and (n,m), and both diagonal rays.
            numerator = 8 * q * m * n
            denominator = p * (m + n) * (m - n)**2
            increments[m**2 + n**2] += round_up(numerator, denominator)

    total = 0
    thresholds = 0
    minimum = None
    for energy, change in enumerate(increments):
        if change:
            thresholds += 1
            total += change
            gap = SCALE * energy - 4 * total
            if gap <= 0:
                raise ArithmeticError(f"The upper bound failed at E = {energy}")
            if minimum is None or (gap, energy) < minimum:
                minimum = gap, energy
    print(f"Checked {thresholds} thresholds through E = {MAX_ENERGY}")
    print(f"Minimum scaled gap {minimum[0]} at E = {minimum[1]}")


if __name__ == "__main__":
    main()
