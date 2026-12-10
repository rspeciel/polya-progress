#!/usr/bin/env python3
"""Exact certificates for the accompanying planar Polya research note.

Uses only the Python standard library. Run this file with Python 3.
No files are read or written. All pass/fail decisions use integer or rational
arithmetic; floating-point conversions appear only in printed diagnostics.

The finite certificate is one part of the proof. The accompanying note proves
the analytic estimate above the cutoff and the Bessel root-index identifications.
"""

from array import array
from fractions import Fraction as Q
from math import isqrt

LIMIT = 3_000_000


def check(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def atan_partial(inverse: int, terms: int) -> Q:
    return sum((Q((-1) ** r, (2 * r + 1) * inverse ** (2 * r + 1))
                for r in range(terms)), Q(0))


def constants_certificate() -> None:
    # Machin: tan(4 atan(1/5) - atan(1/239)) = 1; the angle is in (0, pi/2).
    t = Q(1, 5)
    t2 = 2 * t / (1 - t * t)
    t4 = 2 * t2 / (1 - t2 * t2)
    check((t4 - Q(1, 239)) / (1 + t4 / 239) == 1, "Machin identity")
    pi_lower = 16 * atan_partial(5, 4) - 4 * atan_partial(239, 1)
    pi_upper = 16 * atan_partial(5, 5) - 4 * atan_partial(239, 2)
    check(pi_lower > Q(314159, 100000), "lower bound on pi")
    check(pi_upper < Q(22, 7), "upper bound on pi")

    # Rational majorants for the radicals in the lattice remainder constant.
    check(Q(33, 8) ** 2 > 17, "sqrt(17) bound")
    check(Q(10, 7) ** 2 > 2, "sqrt(2) bound")
    check(Q(63, 50) ** 2 > Q(11, 7), "sqrt(pi/2) bound")
    d_upper = Q(63, 50) * (Q(3, 2) * Q(33, 8) + Q(17, 8)
                           + 3 + Q(10, 7) / 4)
    check(d_upper < 15, "reference geometric constant")
    check(15 * Q(101, 99) ** 2 < 16, "one-percent geometric constant")
    check(Q(3, 2) ** 3 < 4, "12 * 2^(-2/3) < 8")

    # For K >= 1728, delta = K^(-1/3), this bounds the remainder divided by K.
    high_bound = (Q(22, 7) * Q(511, 1000) * (Q(2, 12) + Q(1, 12 ** 5))
                  + Q(1001, 1000) * (Q(8, 12) + Q(16, 41)))
    check(high_bound < Q(4, 3), "analytic high-energy bound")
    check(Q(91, 600) * 1728 > 2, "positive high-energy margin")

    eps = Q(1, 10000)
    r = Q(39254, 100000)
    check(8 * r * (1 + eps) ** 2 < Q(314159, 100000) * (1 - eps) ** 2,
          "finite-energy perturbation margin")
    check((1 + eps) ** 2 * 1728 ** 2 < LIMIT, "overlap of certified regimes")
    print("Rational constants: PASS")
    print("Analytic remainder coefficient upper bound:", high_bound)


def enumerate_by_longitudinal_index(limit: int) -> array:
    counts = array('I', [0]) * (limit + 1)
    # 4(2p+1)^2 + q^2.
    for odd in range(1, isqrt(limit // 4) + 1, 2):
        base = 4 * odd * odd
        for q in range(1, isqrt(limit - base) + 1):
            counts[base + q * q] += 1
    # (2p+1)^2 + 4q^2.
    for odd in range(1, isqrt(limit) + 1, 2):
        base = odd * odd
        for q in range(1, isqrt((limit - base) // 4) + 1):
            counts[base + 4 * q * q] += 1
    return counts


def enumerate_by_transverse_index(limit: int) -> array:
    counts = array('I', [0]) * (limit + 1)
    for q in range(1, isqrt(limit - 4) + 1):
        base = q * q
        for odd in range(1, isqrt((limit - base) // 4) + 1, 2):
            counts[4 * odd * odd + base] += 1
    for q in range(1, isqrt((limit - 1) // 4) + 1):
        base = 4 * q * q
        for odd in range(1, isqrt(limit - base) + 1, 2):
            counts[odd * odd + base] += 1
    return counts


def lattice_certificate() -> None:
    first = enumerate_by_longitudinal_index(LIMIT)
    second = enumerate_by_transverse_index(LIMIT)
    check(first == second, "independent enumeration disagreement")
    del second
    total = 0
    distinct = 0
    min_margin = None
    min_at = None
    count_at_threshold = None
    for e, multiplicity in enumerate(first):
        total += multiplicity
        distinct += int(multiplicity != 0)
        if e == 1728 ** 2:
            count_at_threshold = total
        if e >= 8:
            margin = 39254 * e - 100000 * total
            check(margin >= 0, f"lattice certificate failed at {e}")
            if min_margin is None or margin < min_margin:
                min_margin, min_at = margin, e
    check(total == 1177467, "unexpected total mode count")
    check(distinct == 422540, "unexpected number of distinct jumps")
    check((min_margin, min_at) == (10302, 13), "unexpected minimum margin")
    check(count_at_threshold == 1171937, "unexpected count at analytic threshold")
    print("Lattice certificate: PASS")
    print("Integer energies checked: 8 through", LIMIT)
    print("Modes, including multiplicities:", total)
    print("Distinct jumps:", distinct)
    print("Minimum of 39254*e - 100000*C(e):", min_margin, "at e =", min_at)
    print("C(1728^2):", count_at_threshold)


def normalized_bessel_interval(n: int, x: Q, degree: int = 60) -> tuple[Q, Q]:
    """Enclose n!*(2/sqrt(x))^n*J_n(sqrt(x)) by an alternating tail."""
    check(n >= 0 and x >= 0 and degree >= 4, "invalid Bessel arguments")
    term = Q(1)
    partial = term
    for r in range(1, degree + 1):
        term *= -x / (4 * r * (n + r))
        partial += term
    next_term = term * (-x / (4 * (degree + 1) * (n + degree + 1)))
    check(x < 4 * (degree + 2) * (n + degree + 2),
          "alternating tail is not decreasing")
    other = partial + next_term
    return min(partial, other), max(partial, other)


def certified_sign(n: int, x: Q) -> int:
    lo, hi = normalized_bessel_interval(n, x)
    if lo > 0:
        return 1
    if hi < 0:
        return -1
    raise AssertionError(f"Bessel sign was not certified at n={n}, x={x}")


def spin_two_shell(n: int, x: Q) -> Q:
    if n == 0:
        return 64 / (x * x) - 2 / x
    return 64 * (n + 1) / (x * x) - Q(8 * (n + 1), n * (n + 2)) / x


def disk_certificate() -> None:
    # Each pair brackets the squared zero, not the zero itself.
    data = [
        (0, 1, 5783185, 5783186, 1, -1),
        (1, 1, 14681970, 14681971, 1, -1),
        (2, 1, 26374616, 26374617, 1, -1),
        (0, 2, 30471262, 30471263, -1, 1),
        (3, 1, 40706465, 40706466, 1, -1),
    ]
    lower_trace = Q(0)
    upper_trace = Q(0)
    for n, k, left, right, s_left, s_right in data:
        a, b = Q(left, 10 ** 6), Q(right, 10 ** 6)
        check(certified_sign(n, a) == s_left, f"left endpoint for ({n},{k})")
        check(certified_sign(n, b) == s_right, f"right endpoint for ({n},{k})")
        # The shell functions are decreasing throughout these intervals.
        check(b < (64 if n == 0 else 16 * n * (n + 2)),
              "shell monotonicity interval")
        lower_trace += spin_two_shell(n, b)
        upper_trace += spin_two_shell(n, a)
    check(certified_sign(4, Q(41)) == 1, "J_4(sqrt(41)) must be positive")
    check(lower_trace > Q(206593, 100000), "rank-eight lower bound")
    check(upper_trace < Q(206595, 100000), "rank-eight upper bound")
    print("Disk Bessel sign and rank-eight trace certificate: PASS")
    print("Certified: 2.06593 < F_8^(2) < 2.06595")
    print("Rational lower bound (decimal display only):", float(lower_trace))
    print("Rational upper bound (decimal display only):", float(upper_trace))


def main() -> None:
    constants_certificate()
    lattice_certificate()
    disk_certificate()
    print("All exact certificates passed.")


if __name__ == '__main__':
    main()
