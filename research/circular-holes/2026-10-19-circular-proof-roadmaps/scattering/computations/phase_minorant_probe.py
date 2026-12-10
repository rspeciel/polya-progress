#!/usr/bin/env python3
"""Diagnostic checks only; the scalar inequality has an analytic proof in the roadmap."""
import json
import math
from pathlib import Path

def f(x):
    return (1-math.cos(x))*(2+0.75*math.cos(x)-0.75*math.sin(x))

def derivative(x):
    return 1.25*math.sin(x)+0.75*math.sin(2*x)-0.75*math.cos(x)+0.75*math.cos(2*x)

n=200000
angles=[2*math.pi*j/n for j in range(1,n)]
ratios=[(f(x)/x,x) for x in angles]
sqrt17=math.sqrt(17)
alpha=2*math.atan((-3+sqrt17)/2)
beta=2*math.pi+2*math.atan((-3-sqrt17)/2)
a=math.sqrt(1+math.sqrt(46)/8)
b=3*complex(1,1)/(8*a)
out={
    "status":"floating-point diagnostic, not interval certification",
    "grid_points":n-1,
    "max_f_over_angle_and_angle":max(ratios),
    "factor_derivative_max_error":max(abs(1-derivative(x)-(1-2*math.sin(x))*(1+3*math.cos(x)-3*math.sin(x))/4) for x in angles),
    "factor_square_max_error":max(abs(f(x)-abs((a+b*complex(math.cos(x),math.sin(x)))*(1-complex(math.cos(x),math.sin(x))))**2/2) for x in angles),
    "local_minima":[{"angle":x,"F":x-f(x)} for x in (alpha,beta)],
    "analytic_lower_bounds_at_minima":[(11*sqrt17-45)/24,(19-3*sqrt17)/24],
    "mean_normalized":13/(16*math.pi),
    "disk_asymptotic_coefficient":13/(8*math.pi),
    "excess_over_half":13/(8*math.pi)-0.5,
    "compression_counterexample":{"correct_compression":5/(8*math.pi),"incorrect_substitution":13/(16*math.pi)},
}
destination=Path(__file__).with_name("phase_minorant_probe.json")
destination.write_text(json.dumps(out,indent=2)+"\n")
print(json.dumps(out,indent=2))
