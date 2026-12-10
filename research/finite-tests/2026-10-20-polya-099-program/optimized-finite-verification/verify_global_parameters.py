#!/usr/bin/env python3
"""Exact localization, rank, and geometric size budgets for the 99% program.

Only the Python standard library is used. Acceptance uses rational arithmetic
and outward square-root bounds. Decimals and timings are diagnostic. This is
a parameter certificate, not the complete finite geometric verification.
"""

from fractions import Fraction as F
from math import isqrt
from time import perf_counter
import json


BITS = 180
SCALE = 1 << BITS


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def floorq(x):
    return x.numerator // x.denominator


def ceilq(x):
    return -((-x.numerator) // x.denominator)


def sqrt_bounds(x):
    x = F(x)
    require(x >= 0, "negative square-root argument")
    n = isqrt((x.numerator * SCALE * SCALE) // x.denominator)
    return F(n, SCALE), F(n + 1, SCALE)


def atan_bounds(x, terms):
    x = F(x)
    partial = sum(((-1) ** j) * x ** (2*j + 1) / (2*j + 1)
                  for j in range(terms))
    omitted = ((-1) ** terms) * x ** (2*terms + 1) / (2*terms + 1)
    return min(partial, partial + omitted), max(partial, partial + omitted)


def pi_bounds():
    a, b = atan_bounds(F(1, 5), 90)
    c, d = atan_bounds(F(1, 239), 30)
    lo, hi = 16*a - 4*d, 16*b - 4*c
    # Round outward to keep all subsequent rational computations compact.
    return F(floorq(lo*SCALE), SCALE), F(ceilq(hi*SCALE), SCALE)


def collar_z_upper(epsilon, v, pi_hi, iterations=8):
    # Arithmetic-geometric mean recurrence, with rigorous endpoint propagation.
    al, ah = sqrt_bounds(v + epsilon)
    bl, bh = sqrt_bounds(epsilon)
    for _ in range(iterations):
        new_al, new_ah = (al + bl)/2, (ah + bh)/2
        new_bl, _ = sqrt_bounds(al*bl)
        _, new_bh = sqrt_bounds(ah*bh)
        al, ah, bl, bh = new_al, new_ah, new_bl, new_bh
    _, root_hi = sqrt_bounds(1 + epsilon)
    return pi_hi*root_hi/(2*bl), bl


def square_count_from_pi(side, pi_value):
    radius_squared = (F(side)/pi_value)**2
    cap = floorq(radius_squared)
    # p,q >= 1; isqrt counts the permitted positive q exactly.
    return sum(isqrt(cap - p*p)
               for p in range(1, isqrt(cap - 1) + 1))


def enclosure(lo, hi):
    return {"lower": str(lo), "upper": str(hi),
            "lower_decimal": float(lo), "upper_decimal": float(hi)}


def main():
    started = perf_counter()
    beta, theta = F(99, 100), F(49977, 50000)
    s, q, a = F(1, 640), F(6, 19), F(51, 80)
    delta, rho_bulk = F(3, 8000), F(12501, 12500)
    epsilon, v, L = F(3, 5000), F(33, 50), 6830
    pl, ph = pi_bounds()
    rl, rh = sqrt_bounds(3)
    C_lo = 1 + (3 + 36*rl/19)*s/ph + 201*rl*s*s/(152*ph)
    C_hi = 1 + (3 + 36*rh/19)*s/pl + 201*rh*s*s/(152*pl)
    z_hi, agm_lower = collar_z_upper(epsilon, v, ph)
    # A short readable upper endpoint used in the printed proof.
    z_print = F(ceilq(z_hi*10**9), 10**9)
    require(0 < z_hi < z_print < F(L, 2), "collar width is invalid")
    collar_fraction = 4*z_print/L - 4*z_print*z_print/(L*L)
    feedback = (1 + epsilon + v)*collar_fraction
    require(0 < feedback < 1, "localization feedback is not a contraction")
    final_ratio = beta*(1 + epsilon)*C_hi/(theta*(1 - feedback))
    require(final_ratio < 1, "the global 99% budget failed")
    require(final_ratio < F("0.999994740345"),
            "the printed global-budget upper bound failed")
    require(theta*rho_bulk/(1-delta) < 1, "bulk/area budget failed")

    count_lower = square_count_from_pi(L, ph)
    count_upper = square_count_from_pi(L, pl)
    require(count_lower == count_upper, "square-count enclosure is ambiguous")
    J = count_lower
    Ac_lo, Ac_hi = 4*pl*theta*J, 4*ph*theta*J
    require(Ac_hi/2 + 4*s < 23_300_000,
            "the finite enumeration diameter guard failed")
    as_lo, as_hi = 3*rl*s*s/2, 3*rh*s*s/2
    fine_low = floorq(Ac_lo/as_hi)
    fine_high = floorq(Ac_hi/as_lo)
    require(fine_low == fine_high, "fine-cell cap enclosure is ambiguous")
    coarse_cap_upper = ((Ac_hi*(1+4*s) + 16*ph*s*s)/(a*a)
                        + 2*Ac_hi/(pl*a) + 16*s/a + 1)
    coarse_cap_lower = ((Ac_lo*(1+4*s) + 16*pl*s*s)/(a*a)
                        + 2*Ac_lo/(ph*a) + 16*s/a + 1)
    require(floorq(coarse_cap_lower) == floorq(coarse_cap_upper),
            "coarse-support cap enclosure is ambiguous")
    good_lo = floorq(Ac_lo/((1-delta)*a*a))
    good_hi = floorq(Ac_hi/((1-delta)*a*a))
    require(good_lo == good_hi, "good-cell cap enclosure is ambiguous")

    # Recorded prior active dimension; do not silently change its threshold.
    old_dimension = 1150899528

    # Exact contact-centered motif charge, using R=6s and e=6*a_s:
    # min(2*sqrt(pi*e),2*(R-s)) = 10s, because 36*pi*sqrt(3)>100.
    require(Ac_hi < 50_000_000, "motif example area cap failed")
    require(766096 < 876**2 and F(1012, 3) < 19**2,
            "motif cutoff square-root bounds failed")
    require(50_000_000 < 7072**2, "motif area square-root bound failed")
    motif_upper = 7072*(876+19)
    require(36*pl*rl > 100, "the contact-centered radial charge failed")
    motif_charge = F(10**9)*10*s
    require(motif_charge == 15_625_000 > motif_upper,
            "motif forced perimeter lower bound failed")

    result = {
        "scope": "Exact parameter and size certificates, not the full enumeration",
        "parameters": {"beta": str(beta), "theta": str(theta),
            "s": str(s), "q": str(q), "a": str(a), "delta": str(delta),
            "rho_bulk": str(rho_bulk), "epsilon": str(epsilon),
            "v": str(v), "L": L},
        "pi": enclosure(pl, ph), "sqrt3": enclosure(rl, rh),
        "C_hull": enclosure(C_lo, C_hi),
        "collar_z_upper": str(z_print), "collar_z_decimal": float(z_print),
        "AGM_iterations": 8, "AGM_lower": str(agm_lower),
        "collar_fraction_upper": str(collar_fraction),
        "collar_feedback_upper_decimal": float(feedback),
        "global_ratio_upper_exact": str(final_ratio),
        "global_ratio_upper_decimal": float(final_ratio),
        "global_margin_ppm": float((1-final_ratio)*10**6),
        "bulk_ratio_exact": str(theta*rho_bulk/(1-delta)),
        "J": J, "active_weight_cap": enclosure(Ac_lo, Ac_hi),
        "enumeration_diameter_upper": 23_300_000,
        "fine_cell_cap": fine_high,
        "coarse_support_cap": floorq(coarse_cap_upper),
        "good_cell_cap": good_hi,
        "raw_face_moment_dimension_cap": 8*good_hi,
        "active_dimension_after_local_boundary_cosine_elimination": 4*good_hi,
        "previous_dimension_cap": old_dimension,
        "dimension_cap_ratio": float(F(4*good_hi, old_dimension)),
        "motif_example": {"area_cap": 50_000_000,
            "localized_perimeter_upper": motif_upper,
            "forced_perimeter_lower": int(motif_charge)},
        "acceptance_arithmetic": "integers and outward rational intervals",
        "elapsed_seconds": perf_counter()-started,
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
