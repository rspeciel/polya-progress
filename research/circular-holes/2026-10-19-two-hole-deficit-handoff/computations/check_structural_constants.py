"""Exact checks of the addendum's sector arithmetic and rectangle example.

Prints JSON only. Does not verify phase identities, the minorant, uniform
semiclassical propagation, or PDE bracketing and spectral completeness.
"""
from fractions import Fraction as F
import json


def atan_bounds(x, terms=14):
    s = sum(((-1)**j*x**(2*j+1)/(2*j+1)
             for j in range(terms)), F(0))
    other = s + (-1)**terms*x**(2*terms+1)/(2*terms+1)
    return min(s, other), max(s, other)


def count_dd(width, height, energy):
    return sum(F(m*m)/width**2 + F(n*n)/height**2 <= energy
               for m in range(1, 10) for n in range(1, 10))


def count_channel(width, height, energy):
    # Vertical sides retain Dirichlet data; horizontal cuts carry Neumann data.
    return sum(F(m*m)/width**2 + F(n*n)/height**2 <= energy
               for m in range(1, 10) for n in range(10))


a, b = atan_bounds(F(1, 5)), atan_bounds(F(1, 239))
pi_lo, pi_hi = 16*a[0]-4*b[1], 16*a[1]-4*b[0]
assert 3 < pi_lo < pi_hi < F(3927, 1250)
# Small radius: alpha>1/6 and beta<3/10; t^(1/3)<t/10 at t>=32.
assert F(1, 2)-1/pi_lo > F(1, 6)
assert F(9, 8)*(pi_hi/4)**2 < 1
assert 32**2 > 1000
assert F(1, 6)-F(1, 8)-F(3, 100) == F(7, 600)
assert F(7, 600)*32-F(1, 4) > 0
# Central cost is increasing for r<=1/2 and decreasing for r>=1/2.
assert F(33, 50)-F(3, 5) > 0
assert (F(3, 5)+F(33, 50))/2 == F(63, 100)
assert F(2, 3)-F(63, 100) == F(11, 300)
assert F(389, 600)-F(63, 100) == F(11, 600)
assert F(11, 600)*3000-1 > 0
# Thin sector: radial exclusion and explicit linear reserve at 3000.
assert pi_lo**2/9-F(1, 4*2700**2) > 1
assert (F(149, 100)-F(6, 5))*3000+2 > 0
thin_slope = 2/(5*pi_hi)-F(63, 500)
thin_margin = thin_slope*3000-(25/(3*pi_lo)+1)
assert thin_slope > 0 and thin_margin > 0

energy = F(201, 100)
outer = (F(73, 25), F(1))
hole = (F(9, 10), F(49, 50))
counts = {
    "outer_rectangle": count_dd(*outer, energy),
    "each_hole": count_dd(*hole, energy),
    "each_small_trial_rectangle": count_dd(F(101, 100), F(1), energy),
    "large_trial_rectangle": count_dd(F(201, 100), F(1), energy),
    "central_channels": [count_channel(w, F(49, 50), energy)
                         for w in [F(1, 100), F(1, 10), F(101, 100)]],
}
# Modes outside the finite loop are excluded by either m>=10 or n>=10.
assert 100/max(outer[0], hole[0], F(201, 100))**2 > energy
assert counts == {"outer_rectangle": 2, "each_hole": 0,
                  "each_small_trial_rectangle": 1,
                  "large_trial_rectangle": 2, "central_channels": [0, 0, 1]}
assert 2500 > energy  # Dirichlet--Neumann top/bottom strip threshold.
hole_area = hole[0]*hole[1]
outer_area = outer[0]*outer[1]
coeff_hole = hole_area*energy/4
coeff_fill = (outer_area-hole_area)*energy/4
coeff_omega = (outer_area-2*hole_area)*energy/4
assert coeff_hole == F(88641, 200000)
assert coeff_fill == F(204819, 200000)
assert coeff_omega == F(58089, 100000)
assert coeff_fill*pi_lo-2 > 0 and coeff_omega*pi_lo-1 > 0
assert coeff_omega*pi_hi-2 < 0
print(json.dumps({
    "status": "PASS",
    "thin_sector_margin_lower": str(thin_margin),
    "rectangle_separated_mode_counts": counts,
    "rectangle_area_coefficients": list(map(str, [coeff_hole, coeff_fill,
                                                   coeff_omega])),
    "scope": "Exact sector constants and finite separated-mode/area arithmetic. "
             "The PDE inclusion, cuts and bracketing remain source arguments; "
             "no circular comparison, moment theorem, phase formula, or full "
             "proof audit is certified."
}, indent=2))
