"""Certify the single-side outer-strip bounds at the five-billion-hole test."""

from fractions import Fraction
from math import ceil, floor, isqrt
from pathlib import Path
from runpy import run_path


def sqrt_bounds(value):
    scale = 10**14
    scaled = value * scale**2
    lower = isqrt(scaled.numerator // scaled.denominator)
    return Fraction(lower, scale), Fraction(lower + 1, scale)


def check():
    original = Path(__file__).resolve().parents[1] / (
        "2026-11-24-regular-witness-lattice-test/rectangle_count.py"
    )
    lattice = run_path(str(original))
    pi_lo, pi_hi = lattice["pi_bounds"]()
    m = 5_250_000
    t = Fraction(5336, 1469997999)
    holes = 5_000_000_000
    removed = 56 * holes
    c = 1 - t / 2
    cp = 1 - t / 4
    sqrt_t_lo, sqrt_t_hi = sqrt_bounds(t)
    pi_used = Fraction("3.14159")
    sqrt_used = Fraction("0.00190524")
    mixed_sqrt_used = Fraction("0.00190525")
    if not (pi_used < pi_lo and t < sqrt_used**2
            and t / cp < mixed_sqrt_used**2):
        raise ArithmeticError("incorrect rational majorants")

    full = lattice["square_graph_count"](m, t, pi_lo, pi_hi)
    graph_cost = m**2 + 7*m - Fraction(7, 2)*holes
    budget_lo = t * graph_cost / (4 * pi_hi)
    budget_hi = t * graph_cost / (4 * pi_lo)
    if full != 7_958_533 or not (
        floor(budget_lo) == floor(budget_hi) == 7_956_692
    ):
        raise ArithmeticError("parent count or cost changed")
    loss_lo = t * removed / (16 * pi_hi) - m * sqrt_t_hi
    loss_hi = t * removed / (16 * pi_lo) - m * sqrt_t_lo
    if ceil(loss_lo) != 10_218 or ceil(loss_hi) != 10_218:
        raise ArithmeticError("conjectured benchmark loss not isolated")
    print(f"Filled count {full}, graph loss needed {full - floor(budget_lo)}, "
          f"conjectured loss {ceil(loss_lo)}")

    for width, expected in ((100_000, 7_956_421), (94_000, 7_947_322)):
        area_term = t * (m*width - removed) / (2 * pi_used * c)
        interface_term = m * (2*sqrt_used + t) / (2 * pi_used * c)
        a = m - width + Fraction(1, 2)
        b = m + 1
        rectangle_term = t*a*b/(4*pi_used*cp) + b*mixed_sqrt_used/(2*pi_used)
        upper = floor(area_term + interface_term + rectangle_term)
        if upper != expected:
            raise ArithmeticError(f"unexpected upper bound at width {width}")
        print(f"Strip {width}: count at most {upper}, loss at least {full - upper}")


if __name__ == "__main__":
    check()
