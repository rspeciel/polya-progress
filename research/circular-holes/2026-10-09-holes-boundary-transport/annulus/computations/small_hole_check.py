"""Convergence and small-hole scaling for the n=2 obstruction; diagnostic only."""
import json
import math
from pathlib import Path
import sys
sys.dont_write_bytecode = True
import numpy as np
from relative_transport import libm, bisect, unitary, truncation_bound
from compare_counts import numerical_winding


beta = bisect(lambda t: libm.jn(2, t), 5.0, 5.3)


def outer(s):
    ratio = libm.jn(2, s) / libm.yn(2, s)
    return bisect(lambda t: libm.jn(2, t) - ratio * libm.yn(2, t),
                  beta - 1e-12, beta + max(1e-8, s**4))


results = {"kind": "floating-point; exact asymptotic proof is in ../RESULT.md", "beta": beta,
           "convergence": [], "scaling": []}
for n, quadrature in ((24, 60), (32, 80), (48, 120), (80, 160), (120, 240)):
    s = .25
    t = outer(s) + 1e-6
    us = unitary(s, n, quadrature)[0]
    result = numerical_winding(us, t, s, n, quadrature)
    result.update({"s": s, "t": t, "dimension": n, "quadrature_order": quadrature,
                   "exact_arithmetic_tail_bound": truncation_bound(s, n) + truncation_bound(t, n)})
    results["convergence"].append(result)
for s in (.25, .125, .0625, .03125):
    t = outer(s)
    us = unitary(s, 64, 160)[0]
    result = numerical_winding(us, t, s, 64, 160)
    result.update({"s": s, "t": t, "outer_shift_over_s4": (t - beta) / s**4,
                   "negative_phase_over_s2": result["negative_phase_closest_to_zero"] / s**2})
    results["scaling"].append(result)
Path(__file__).with_name("small_hole_check_results.json").write_text(json.dumps(results, indent=2) + "\n")
print(json.dumps(results, indent=2))
