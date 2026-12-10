"""Exact finite quarter-disk test for the averaged mixed square."""
from array import array
from fractions import Fraction
from math import isqrt


def atan_sum(reciprocal, terms):
    return sum(
        Fraction((-1) ** j, (2 * j + 1) * reciprocal ** (2 * j + 1))
        for j in range(terms)
    )


def verify():
    # Machin's identity and the alternating arctangent series.
    pi_lower = Fraction(333, 106)
    pi_upper = Fraction(355, 113)
    assert pi_lower < 16 * atan_sum(5, 6) - 4 * atan_sum(239, 3)
    assert 16 * atan_sum(5, 7) - 4 * atan_sum(239, 2) < pi_upper

    def critical_mass(p):
        return (1 + p ** 2) ** 2 - (1 - 2 * p + 2 * p ** 2) ** 2

    # These brackets need more precision than 333/106 supplies.
    exact_lower = 16 * atan_sum(5, 6) - 4 * atan_sum(239, 3)
    exact_upper = 16 * atan_sum(5, 7) - 4 * atan_sum(239, 2)
    assert 16 * critical_mass(Fraction(35842, 100000)) < 5 * exact_lower
    assert 16 * critical_mass(Fraction(35843, 100000)) > 5 * exact_upper

    p = Fraction(9, 25)
    c = p ** 2
    b = 2 * p * (1 - p)
    a = 1 - b
    cutoff = 900
    assert 2 * c + ((a - b) * Fraction(3, 2) + b) / (2 * isqrt(cutoff)) + c ** 2 / cutoff < a / 2
    assert c ** 2 < Fraction(1, 16)

    denominator = p.denominator ** 2
    weights = [int(denominator * c)] + [
        int(denominator * (b if i % 2 else a))
        for i in range(1, 2 * cutoff + 1)
    ]
    assert (weights[0], weights[1], weights[2]) == (81, 288, 337)
    max_k = (2 * cutoff) ** 2
    histogram = array("q", [0]) * (max_k + 1)
    # All entries are nonnegative and bounded by total mass.
    assert sum(weights) ** 2 < 2 ** 63
    for i, x_weight in enumerate(weights):
        i_sq = i * i
        for j in range(isqrt(max_k - i_sq) + 1):
            histogram[i_sq + j * j] += x_weight * weights[j]

    count = histogram[0]
    jumps = 0
    for k in range(1, max_k + 1):
        increment = histogram[k]
        if not increment:
            continue
        count += increment
        jumps += 1
        if k == 5:
            assert count == denominator ** 2 * critical_mass(p)
            assert 16 * count > pi_upper * k * denominator ** 2
            continue
        assert 16 * pi_lower.denominator * count <= pi_lower.numerator * k * denominator ** 2, k
    print(f"Verified {jumps} positive jumps through k={max_k}; k=5 uses the defining root.")


if __name__ == "__main__":
    verify()
