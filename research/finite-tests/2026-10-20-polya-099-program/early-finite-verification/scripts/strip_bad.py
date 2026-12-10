"""Bad-cell boundary columns: certificate boundary error relative to the exact Dirichlet strip.

Strip = [bad] + [good]*(M-2) + [bad], empty beyond.  The exact comparison domain
is the Dirichlet strip of width (M-2+2f)a (each bad column occupied on its inner
fraction f).  e = (count_disc - count_exact) * 4pi / 2 is the per-side excess in
units of 1/(4pi) eigenvalues per unit length: e = 0 reproduces the true Dirichlet
deficit, e = 1 means the boundary deficit is lost entirely, e = 2 is Neumann-like.
"""
import numpy as np
from strip import build, count_per_length, exact_strip, A

a = A
M = 120
print(f"strip of {M} columns, a = 3/8")
res = {}
for kind, rel in [("gram", False), ("Bdagger", False), ("Bdagger", True), ("area", False), ("area", True)]:
    row = []
    for f in (0.1, 0.25, 0.5, 0.75, 0.9):
        types = ["bad"] + ["good"] * (M - 2) + ["bad"]
        c = count_per_length(build(types, a, bad_kind=kind, f=f, release_bad=rel), a)
        ex = exact_strip((M - 2 + 2 * f) * a)
        e = (c - ex) * 4 * np.pi / 2
        row.append(e)
    res[(kind, rel)] = row
    print(f"{kind:8s} released={rel!s:5s}  e(f) for f=0.1,0.25,0.5,0.75,0.9:", " ".join(f"{x:7.3f}" for x in row))
