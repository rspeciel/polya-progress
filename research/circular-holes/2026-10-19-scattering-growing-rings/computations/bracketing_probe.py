"""Floating disk/annulus counts for the exact necklace Neumann bracketing.

The geometric band estimate is analytic. These remaining separated spectral
counts are diagnostic, not interval-certified. A step-halving check is retained.
"""
import ctypes
from fractions import Fraction
import json
import math
from pathlib import Path
import platform
import time

LIB = ctypes.CDLL(None)
for name in ("jn", "yn"):
    f = getattr(LIB, name)
    f.argtypes = (ctypes.c_int, ctypes.c_double)
    f.restype = ctypes.c_double


def derivative(name, n, x):
    f = getattr(LIB, name)
    return -f(1, x) if n == 0 else f(n-1, x) - n * f(n, x) / x


def count_sign_changes(fun, lower, upper, step):
    if lower >= upper:
        return 0
    x, changes = lower, 0
    fx = fun(x)
    while x < upper:
        y = min(x + step, upper)
        fy = fun(y)
        assert math.isfinite(fx) and math.isfinite(fy)
        if fx * fy < 0:
            changes += 1
        x, fx = y, fy
    return changes


def counts(m, step):
    R, beta, alpha = Fraction(13, 20), Fraction(7, 4), Fraction(5, 4)
    a, b, t = R - beta / m, R + beta / m, alpha * m
    disk_frequency = float(a * t)
    neumann_channels = []
    for n in range(math.ceil(disk_frequency) + 1):
        count = count_sign_changes(lambda x: derivative("jn", n, x),
                                   max(float(n), 0.001), disk_frequency, step)
        neumann_channels.append(count)
    # The Neumann constant state is not a positive derivative zero.
    ND = 1 + neumann_channels[0] + 2 * sum(neumann_channels[1:])
    annulus_channels = []
    endpoint_ratios = []
    for n in range(math.ceil(float(t)) + 1):
        def terms(x):
            return (derivative("jn", n, float(b) * x) * LIB.yn(n, x),
                    derivative("yn", n, float(b) * x) * LIB.jn(n, x))
        def cross_product(x):
            v, w = terms(x)
            return v - w
        count = count_sign_changes(cross_product, max(float(n), 0.001), float(t), step)
        annulus_channels.append(count)
        v, w = terms(float(t))
        endpoint_ratios.append(abs(v-w) / (abs(v)+abs(w)))
    NA = annulus_channels[0] + 2 * sum(annulus_channels[1:])
    w = (1 - beta * beta / m) * t * t / 4
    Lm = math.sqrt(float(beta * beta) +
                   2 * float(R * (R + beta / m)) * m*m * (1-math.cos(math.pi/m)))
    bound = float(beta) / Lm * math.pi**2 / (4*(Lm-float(beta))**2)
    return {
        "m": m, "step": step, "t": str(t), "inner_radius": str(a), "outer_inner_radius": str(b),
        "area_budget_exact": str(w), "floor_area_budget": w.numerator//w.denominator,
        "inner_neumann_disk_count": ND, "outer_mixed_annulus_count": NA,
        "bracketing_count": ND+NA, "counting_margin": w.numerator//w.denominator-ND-NA,
        "band_scaled_radius_bound_float": Lm, "band_scaled_eigenvalue_lower_bound_float": bound,
        "minimum_annulus_endpoint_relative_determinant": min(endpoint_ratios),
        "neumann_disk_channels": neumann_channels, "mixed_annulus_channels": annulus_channels,
    }


def main():
    begin = time.monotonic()
    records = []
    for m in (35, 64, 128, 256, 512):
        for step in (0.2, 0.1):
            rec = counts(m, step)
            records.append(rec)
            print({key: rec[key] for key in ("m", "step", "inner_neumann_disk_count",
                                             "outer_mixed_annulus_count", "bracketing_count",
                                             "counting_margin")}, flush=True)
    out = {
        "status": "floating diagnostic, not certified spectral count",
        "platform": platform.platform(), "records": records,
        "elapsed_seconds": time.monotonic()-begin,
        "formula": "J_n'(bt)Y_n(t)-Y_n'(bt)J_n(t)=0; b=13/20+7/(4m)",
        "conventions": "Neumann zero eigenvalue included; positive angular orders counted twice.",
        "limits": [
            "Sign changes on a finite grid do not enclose roots or prove root completeness.",
            "Step-halving agreement is a diagnostic rather than an interval certificate.",
            "The annulus has Neumann inner and Dirichlet outer boundary.",
        ],
    }
    Path(__file__).with_suffix(".json").write_text(json.dumps(out, indent=2)+"\n")


if __name__ == "__main__":
    main()
