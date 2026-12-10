"""Exact counts and constants for the full Dirichlet square moment tests."""

from fractions import Fraction
from math import isqrt
from pathlib import Path
from runpy import run_path


def path_weight(index):
    residue = index % 439
    distance = min(residue, 439 - residue)
    if distance <= 19:
        return 1
    if distance <= 119:
        return 2
    return 0


def positive_disk_weight(radius_squared):
    """Sum w_i w_j over positive integer pairs inside the closed disk."""
    end = isqrt(radius_squared)
    prefix = [0]
    for j in range(1, end + 1):
        prefix.append(prefix[-1] + path_weight(j))
    return sum(
        path_weight(i) * prefix[isqrt(radius_squared - i * i)]
        for i in range(1, end + 1)
    )


def main():
    square_checker = (Path(__file__).resolve().parents[1]
                      / "2026-11-24-regular-witness-lattice-test" / "rectangle_count.py")
    square_tools = run_path(str(square_checker))
    pi_lo, pi_hi = square_tools["pi_bounds"]()
    m = 5_250_000
    d = m + 1
    t = Fraction(5336, 1_469_997_999)
    cost = m*m + 7*m
    budget_lo, budget_hi = t*cost/(4*pi_hi), t*cost/(4*pi_lo)
    if not (Fraction(7_961_747_481, 1000) < budget_lo <= budget_hi
            < Fraction(7_961_747_482, 1000)):
        raise ArithmeticError("Dirichlet-square budget enclosure")
    true_count = square_tools["square_graph_count"](m, t, pi_lo, pi_hi)
    if true_count != 7_958_533:
        raise ArithmeticError("square sine count")
    print("Dirichlet square: true count", true_count, "budget in (7961747.481, 7961747.482)")

    if (2*d != 439 * 23_918 or sum(map(path_weight, range(439))) != 439
            or path_weight(0) != 1 or path_weight(d) != 1):
        raise ArithmeticError("integer period or reflection endpoints")
    disk_radius_squared = 10_137_202
    weighted = positive_disk_weight(disk_radius_squared)
    if (pi_hi**2 * disk_radius_squared >= t*d*d or weighted != 8_044_944
            or weighted <= Fraction(100, 99)*budget_hi):
        raise ArithmeticError("integer multiplicities at the true frequencies")
    print("Mixed moments through 23917, true mode pairs: disk weight", weighted,
          "> (100/99) times the budget")

    k = 730_382
    radius_squared = 49_050
    radius = isqrt(radius_squared)
    full_disk = sum(
        2*isqrt(radius_squared - i*i) + 1 for i in range(-radius, radius+1)
    )
    if (k % 2 or k >= 2*d or 2*radius >= k or full_disk != 154_165
            or 4*pi_hi**2*radius_squared >= k*k*t):
        raise ArithmeticError("nonnegative angular rule or included lattice disk")
    axis_radius_squared = k*k*t / (4*pi_lo**2 * (1-t/4))
    axis_cap = 2*isqrt(axis_radius_squared.numerator // axis_radius_squared.denominator) + 1
    gamma = Fraction(d, k)
    lower_mass = gamma**2*full_disk - gamma*axis_cap + Fraction(1, 4)
    if (axis_cap != 443 or lower_mass != Fraction(1061868969584265355, 133364466481)
            or lower_mass <= budget_hi + 410):
        raise ArithmeticError("boundary correction or relaxed count margin")
    print("Mixed moments through 730381: disk pairs", full_disk, "axis cap", axis_cap)
    print("Corrected low mass >=", lower_mass, "> budget + 410")

    h, trace = 2250, 7_961_748
    max_sites = (Fraction(d*h, h+1)**2 / trace).__floor__()
    if 2*(pi_hi*h/d)**2 >= t or trace <= budget_hi or max_sites != 3_458_791:
        raise ArithmeticError("low sine band or principal-submatrix bound")
    print("Positive commuting matrix: trace", trace, "principal contractions through",
          max_sites, "sites")


if __name__ == "__main__":
    main()
