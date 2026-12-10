"""Exact ancillary checks for the fixed-square refinement obstruction."""

from fractions import Fraction
from itertools import product


def atan_bounds(q, pairs=6):
    """Consecutive alternating partial sums bracket arctan(1/q)."""
    lower = sum(
        Fraction((-1) ** n, (2 * n + 1) * q ** (2 * n + 1))
        for n in range(2 * pairs)
    )
    next_power = 4 * pairs + 1
    return lower, lower + Fraction(1, next_power * q ** next_power)


def check_host():
    a_low, a_high = atan_bounds(5)
    b_low, b_high = atan_bounds(239)
    pi_low = 16 * a_low - 4 * b_high
    pi_high = 16 * a_high - 4 * b_low
    low, high = 10**8 / pi_high**2, 10**8 / pi_low**2
    integer_part = low.numerator // low.denominator
    assert integer_part < low < high < integer_part + 1
    print(f"Host endpoint: {integer_part} < 10^8/pi^2 < {integer_part + 1}")


def check_sectors():
    # Counterclockwise rays are east, northeast, north, west, southwest, south.
    angles = (1, 1, 2, 1, 1, 2)
    assert sum(angles) == 8
    patterns = 0
    straight = 0
    for bits in product((0, 1), repeat=len(angles)):
        if all(bits) or not any(bits):
            continue
        patterns += 1
        sectors = []
        for start in range(len(bits)):
            if not bits[start] or bits[start - 1]:
                continue
            width = 0
            index = start
            while bits[index]:
                width += angles[index]
                index = (index + 1) % len(bits)
            sectors.append(width)
        assert sectors and all(0 < width < 8 for width in sectors)
        if all(width == 4 for width in sectors):
            straight += 1
            assert len(sectors) == 1
    assert (patterns, straight) == (62, 6)
    print(f"Boundary stars: {patterns} patterns, {straight} straight stars")


if __name__ == "__main__":
    check_host()
    check_sectors()
    unit_budget = Fraction(9, 100) * Fraction(4, 3) * Fraction(1, 5) ** 2
    assert unit_budget == Fraction(3, 625)
    print(f"Proposed total budget: {unit_budget}")
