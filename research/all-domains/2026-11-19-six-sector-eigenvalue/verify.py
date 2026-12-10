"""Exact arithmetic for the six-sector proof of area times lambda_3 > 37.

Run with python3 verify.py. Only the Python standard library is needed.
Analytic inputs are the six-sector inequality, Yang's inequality, disk heat
trace rearrangement, Bessel separation on the disk, and free heat domination.
"""

from fractions import Fraction as F
from math import factorial


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def bessel_sign(order, radius):
    """Sign of J_order(radius) from alternating normalized partial sums."""
    term = F(1, factorial(order))
    total = term
    for j in range(1, 36):
        previous = total
        term *= -radius**2 / (4 * j * (order + j))
        total += term
    # radius <= 9, so the term magnitudes decrease beyond index 34.
    check(previous * total > 0, "Bessel sign not enclosed")
    return 1 if total > 0 else -1


def exp_bounds(x):
    """Lower and upper bounds for exp(-x) from degrees 101 and 100."""
    check(F(0) <= x <= 15, "exponential argument out of range")
    term = total = F(1)
    for j in range(1, 102):
        previous = total
        term *= -x / j
        total += term
    return total, previous


def main():
    # Machin's identity and alternating bounds for both arctangents.
    pi_lower = F("3.14159")
    atan_lower = sum(F((-1)**j, (2*j + 1) * 5**(2*j + 1))
                     for j in range(6))
    check(16 * atan_lower - F(4, 239) > pi_lower, "pi lower bound")
    atan_upper = atan_lower + F(1, 13 * 5**13)
    pi_upper = 16 * atan_upper - 4 * (F(1, 239) - F(1, 3 * 239**3))
    check(12 * pi_upper < F("37.7"), "rank-three target cap")

    roots = [(0, "2.40482"), (1, "3.83170"), (2, "5.13562"),
             (0, "5.52007"), (3, "6.38015"), (1, "7.01558"),
             (4, "7.58834"), (2, "8.41724"), (0, "8.65372"),
             (5, "8.77148")]
    roots = [(order, F(radius)) for order, radius in roots]
    width = F(1, 1000)
    # Below 1 the normalized alternating series is positive. For r >= 1
    # the ODE for sqrt(r) J_m(r) has coefficient <= 5/4. Two successive
    # zeros are separated by >= pi/sqrt(5/4) > 1, by Sturm comparison.
    # Angular monotonicity then excludes higher orders once m=6 is checked.
    for m in range(7):
        wanted = [(r, r + width) for order, r in roots if order == m]
        endpoints = set(map(F, range(1, 10)))
        for lo, hi in wanted:
            endpoints.update((lo, hi))
        grid = sorted(endpoints)
        signs = [bessel_sign(m, r) for r in grid]
        changes = [(a, b) for a, b, sa, sb
                   in zip(grid, grid[1:], signs, signs[1:]) if sa != sb]
        check(signs[0] == 1 and changes == wanted, f"root brackets for m={m}")

    ground_lower = pi_lower * roots[0][1]**2
    check((9 * 37 - 12 * ground_lower) / 5 < 23, "first eigenvalue cap")
    check(81 * pi_lower > 250, "disk tail cutoff")
    # With x_1 <= 23 and x_2,x_3 <= 37, the Yang ellipse gives
    # (2 x_4 + x_5)/3 <= 7S/12 + sqrt(3R/8) if x_5 >= 56.
    S = 23 + 2 * 37
    T = 23**2 + 2 * 37**2
    R = F(3, 2) * S**2 - 3 * T
    remainder = F("96.8") - F(7, 12) * S
    check(remainder > 0 and remainder**2 > F(3, 8) * R, "ellipse cap")
    # Each of the k extra Yang summands is >= -z^2/3.
    for z, k in [(136, 2), (165, 3)]:
        check(3*z*z - 4*S*z + 3*T - F(k*z*z, 3) > 0, "tail cap")

    t = F(1, 20)
    pair_lower = F("0.014943")
    # Cube the weighted arithmetic-geometric mean bound to avoid radicals.
    check(F(27, 4) * exp_bounds(3 * t * F("96.8"))[0] > pair_lower**3,
          "fourth and fifth exponential sum")
    domain_lower = pair_lower + sum(exp_bounds(t * x)[0]
                                    for x in (23, 37, 37, 136, 165))
    disk_upper = sum((1 if m == 0 else 2) * exp_bounds(t*pi_lower*r*r)[1]
                     for m, r in roots)
    # On the tail, exp(-t lambda) <= exp(-250(t-1/250)) exp(-lambda/250).
    # Its remaining heat sum is <= 250/(4 pi), since the disk has area 1.
    disk_upper += 250 / (4 * pi_lower) * exp_bounds(250*t - 1)[1]
    check(domain_lower > F("0.64742"), "domain heat lower bound")
    check(disk_upper < F("0.64724"), "disk heat upper bound")
    # Complementary branch for a possible violation at the Weyl threshold.
    h, b = F("22.3"), F("37.7")
    S, T = h + 2*b, h*h + 2*b*b
    R = F(3, 2) * S*S - 3*T
    remainder = F("97.2") - F(7, 12) * S
    check(remainder > 0 and remainder**2 > F(3, 8) * R, "second ellipse")
    for z, k in [(136, 2), (166, 3)]:
        check(3*z*z - 4*S*z + 3*T - F(k*z*z, 3) > 0, "second tail cap")
    pair_lower = F("0.01464")
    check(F(27, 4) * exp_bounds(3*t*F("97.2"))[0] > pair_lower**3,
          "second exponential pair")
    lower = pair_lower + sum(exp_bounds(t*x)[0] for x in (h, b, b, 136, 166))
    check(lower > F("0.64757"), "second domain heat lower bound")
    check(9*b - 5*h - 12*ground_lower < F("9.8"), "six-sector deficit")
    print("PASS: 10 Bessel root brackets through radius 9; all Yang caps.")
    print("Domain heat > 0.64742; disk heat < 0.64724 at time 1/20.")
    print("A rank-three violation requires area times lambda_1 > 22.3.")


if __name__ == "__main__":
    main()
