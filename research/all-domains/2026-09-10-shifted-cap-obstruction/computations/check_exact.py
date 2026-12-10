#!/usr/bin/env python3
"""Exact arithmetic supporting RESULT.md; writes JSON only to standard output.

All assertions use fractions. Decimal strings are displays of certified interval
endpoints, not the arithmetic used to decide signs. The uniform cap proof is
analytic; this program checks its finite arithmetic and transcendental bounds.
"""
from fractions import Fraction as F
from decimal import Decimal, localcontext
import json


def log_bounds(z, n=90):
    assert z > 1
    u = (z - 1) / (z + 1)
    low = 2 * sum((u ** (2*k+1) / (2*k+1) for k in range(n+1)), F(0))
    high = low + 2*u**(2*n+3) / ((2*n+3)*(1-u*u))
    return low, high


def decimal(q):
    with localcontext() as context:
        context.prec = 35
        return str(Decimal(q.numerator) / Decimal(q.denominator))


def interval_record(pair):
    return {"lower_fraction": str(pair[0]), "upper_fraction": str(pair[1]),
            "lower_decimal_display": decimal(pair[0]),
            "upper_decimal_display": decimal(pair[1])}


g0 = F(309, 500)
assert g0*g0+g0-1 == -F(19, 250000)
cutoff_lower = (-F(192,25)+7*g0+8*log_bounds(F(13,5),3)[0]
                -6*log_bounds(1+g0,3)[1]-2*log_bounds(F(2),3)[1])
assert cutoff_lower == F(135696150177225142815833327301751,
                         8918496739798842512377115088492150)
assert cutoff_lower > F(1,100)
support_margin = F(128,25)**2-2*F(128,25)-16
assert support_margin == -F(16,625)

# Algebraic root enclosure: q^2+q-1 is increasing for q >= 0.
glo, ghi = F(0), F(1)
for _ in range(128):
    mid = (glo+ghi)/2
    if mid*mid+mid-1 < 0:
        glo = mid
    else:
        ghi = mid
assert glo*glo+glo-1 < 0 < ghi*ghi+ghi-1
l2 = log_bounds(F(2))
lglo, lghi = log_bounds(1+glo)[0], log_bounds(1+ghi)[1]


def t_bounds(r):
    loglo, loghi = log_bounds(1+r)
    p = 2*r*r-8*r
    return (p+8*loglo+7*glo-6*lghi-2*l2[1],
            p+8*loghi+7*ghi-6*lglo-2*l2[0])


rlo, rhi = F(1), F(8,5)
assert t_bounds(rlo)[1] < 0 < t_bounds(rhi)[0]
for _ in range(64):
    mid = (rlo+rhi)/2
    low, high = t_bounds(mid)
    if high < 0:
        rlo = mid
    elif low > 0:
        rhi = mid
    else:
        raise AssertionError("Increase logarithm/golden-root precision")
assert t_bounds(rlo)[1] < 0 < t_bounds(rhi)[0]

# Closed mass formula, with outward bounds on every signed term.
lrlo, lrhi = log_bounds(1+rlo)[0], log_bounds(1+rhi)[1]
blo = 2-6*ghi-2*lghi-2*l2[1]+4*lrlo+4/(1+rhi)
bhi = 2-6*glo-2*lglo-2*l2[0]+4*lrhi+4/(1+rlo)
assert F(1292711391558357,10**15) < blo < bhi < F(1292711391558358,10**15)
alo, ahi = 4/bhi, 4/blo
assert F(3094271487139925,10**15) < alo < ahi < F(3094271487139926,10**15)


def y_equation_bounds(y):
    low, high = log_bounds(1+y)
    return y-2*high, y-2*low


ylo, yhi = F(2), F(8,3)
assert y_equation_bounds(ylo)[1] < 0 < y_equation_bounds(yhi)[0]
for _ in range(64):
    mid = (ylo+yhi)/2
    low, high = y_equation_bounds(mid)
    if high < 0:
        ylo = mid
    elif low > 0:
        yhi = mid
    else:
        raise AssertionError("Increase logarithm precision")
assert yhi/2 < blo

result = {
    "status": "EXACT ARITHMETIC CHECK PASSED",
    "scope": "Finite arithmetic and rational root/mass enclosures supporting the analytic proof; no eigenvalue or full mixed-ratio dual certificate",
    "log_series_last_index": 90,
    "golden_root_bisections": 128,
    "transcendental_root_bisections": 64,
    "T_at_8_over_5_certified_lower_bound": str(cutoff_lower),
    "two_active_support_polynomial_bound": str(support_margin),
    "gamma": interval_record((glo,ghi)),
    "R_star": interval_record((rlo,rhi)),
    "B": interval_record((blo,bhi)),
    "coefficient_ceiling_in_units_pi": interval_record((alo,ahi)),
    "y": interval_record((ylo,yhi)),
    "old_flat_mass": interval_record((ylo/2,yhi/2)),
    "mass_gain": interval_record((blo-yhi/2,bhi-ylo/2)),
}
print(json.dumps(result, indent=2))
