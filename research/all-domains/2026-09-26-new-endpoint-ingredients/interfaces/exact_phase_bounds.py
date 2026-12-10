#!/usr/bin/env python3
"""Exact rational checks for the analytic variable-width phase obstruction."""
from fractions import Fraction as F
from pathlib import Path
import json

delta=F(1,1000000)
root_delta=F(1,1000)
tmax=F(251,1000)
pi_upper=F(22,7)
assert (1+3*delta)**3<2
assert F(1,4)+2*delta<tmax
cosh_bound=1/(1-tmax*tmax)
sinh_div_root_two_bound=tmax/(1-tmax*tmax/3)
assert cosh_bound<F(11,10)
assert sinh_div_root_two_bound<F(27,100)
assert 2*F(1,4)-sinh_div_root_two_bound>F(23,100)
assert F(9,10)/F(27,100)>3
assert F(11,10)/F(23,100)<5
assert 6*delta<9*root_delta**2<1
derivative_lower=1/(104*pi_upper*root_delta)
assert derivative_lower>3
area_rate_upper=(1+3*delta)/4
assert area_rate_upper<F(1,2)
assert F(173,200)**2<F(3,4)<F(7,8)**2
assert F(173,200)-F(5,8)==F(6,25)
assert F(7,8)-F(5,8)+2*delta<tmax
radial_cosh_bound=1/(1-tmax*tmax/2)
radial_sinh_bound=tmax/(1-tmax*tmax/6)
assert radial_cosh_bound<F(21,20)
assert radial_sinh_bound<F(13,50)
assert 2*F(6,25)-radial_sinh_bound>F(11,50)
assert F(19,20)/F(13,50)>3
assert F(21,20)/F(11,50)<5
assert 3*derivative_lower>3
result={"status":"PASS", "arithmetic":"Python exact Fraction",
        "delta":str(delta),"t_upper":str(tmax),
        "cosh_sqrt_two_t_upper":str(cosh_bound),
        "sinh_sqrt_two_t_div_sqrt_two_upper":str(sinh_div_root_two_bound),
        "phase_derivative_strict_lower":str(derivative_lower),
        "area_rate_upper":str(area_rate_upper),
        "radial_cosh_t_upper":str(radial_cosh_bound),
        "radial_sinh_t_upper":str(radial_sinh_bound),
        "radial_phase_derivative_strict_lower":str(3*derivative_lower),
        "scope":"Rational constants in PHASE_REPLACEMENT.md; analytic ODE and exact geometric-form proof remain separate"}
output=json.dumps(result,indent=2)+"\n"
(Path(__file__).resolve().parent/"phase_bounds.json").write_text(output)
print(output,end="")
