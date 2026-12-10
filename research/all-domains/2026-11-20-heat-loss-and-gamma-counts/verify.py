"""Exact finite comparisons in the gamma shape 7/3 estimate."""

from fractions import Fraction as Q
from math import factorial


def main():
    shape_offset = Q(1, 3)
    cutoff = Q(9, 2)
    slope = Q(359, 1000)
    argument = slope * cutoff

    exp_upper = sum(argument**j / factorial(j) for j in range(9))
    exp_upper += argument**9 / factorial(9) / (1 - argument / 10)
    assert exp_upper < (1 + cutoff) ** 2 / 6

    terms = [(-slope) ** j / factorial(j) for j in range(9)]
    integral = -sum(
        terms[j] * cutoff**j / (j - shape_offset) for j in range(1, 9)
    )
    integral -= sum(
        term * cutoff ** (j + 1) / (j + 1 - shape_offset)
        for j, term in enumerate(terms)
    )
    integral += 1 / shape_offset - 6 * sum(
        (-1) ** j * cutoff ** (-j - 1) / (1 + shape_offset + j)
        for j in range(3)
    )
    assert integral > Q(1, 200)
    print(f"Verified the exponential comparison and positive integral bound {integral}.")


if __name__ == "__main__":
    main()
