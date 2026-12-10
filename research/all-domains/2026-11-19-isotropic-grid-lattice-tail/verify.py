"""Verify the two primitive-vector sums bounding ellipse lattice counts."""

from math import gcd, isqrt

SCALE = 65536


def ceil_sqrt_ratio(numerator, denominator):
    root = isqrt(numerator // denominator)
    return root + (root * root * denominator < numerator)


def primitive_sum(aspect_numerator, aspect_denominator):
    """Return an integer upper bound on SCALE times the sum before 4/(3√s)."""
    total = 0
    # The summand vanishes at r >= 15, where r² = (x/s)² + y².
    for x in range(-37, 38):
        for y in range(-15, 16):
            if gcd(x, y) != 1:
                continue
            length_numerator = (x * aspect_denominator) ** 2 + (y * aspect_numerator) ** 2
            length_floor = isqrt(SCALE**2 * length_numerator // aspect_numerator**2)
            if length_floor >= 15 * SCALE:
                continue
            # length_floor/SCALE is a positive lower bound for r.
            # 1/(2r) - 1/30 <= (15*SCALE-length_floor)/(30*length_floor).
            numerator = SCALE**2 * (15 * SCALE - length_floor) ** 3
            denominator = (30 * length_floor) ** 3
            total += ceil_sqrt_ratio(numerator, denominator)
    return total


def verify():
    circle = primitive_sum(1, 1)
    ellipse = primitive_sum(2415, 1000)  # upper bound on 1+sqrt(2)
    if (circle, ellipse) != (311692, 818316):
        raise ArithmeticError((circle, ellipse))
    # Multiply out K_1 < 7, K_{1+√2} < 23/2, using 1/√(1+√2) < 13/20.
    if 4 * circle >= 7 * 3 * SCALE or 2 * 4 * 13 * ellipse >= 23 * 3 * 20 * SCALE:
        raise ArithmeticError("Primitive-vector estimate failed")
    print("Primitive sums:", circle, ellipse)
    print("K_1 < 7 and K_(1+sqrt(2)) < 23/2")


if __name__ == "__main__":
    verify()
