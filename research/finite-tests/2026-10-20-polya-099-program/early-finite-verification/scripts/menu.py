"""Trade-off menu: for a target uniform constant alpha, which window L (rank cutoff J)
and certified local constant c0 does the collar bootstrap require?

alpha = c0 * F(L),  F(L) = max_{eps,v} (1 - (1+eps+v) f(W,L)) / (1+eps)   (raster-free form)
The finite task is then:  m_j >= 4 pi c0 j  for 1 <= j <= J = N_{(0,L)^2}(1).

Also reported: the boundary-bump class-count estimate (classes.py logic) for the largest
active disk, with delta = 1/c0 - 1, and the coarse-cell count of the largest instance.
"""
import numpy as np
from math import isqrt, pi, sqrt
from scipy.integrate import quad
from classes import H2, bump_geometry

def W(eps, v):
    return sqrt(1 + eps) * quad(lambda t: 1 / sqrt(eps + v * np.sin(t) ** 2), 0, pi / 2, limit=400)[0]

EPS = np.geomspace(1e-4, 0.3, 50)
VS = np.linspace(0.05, 3.0, 50)
WTAB = {(e, v): W(e, v) for e in EPS for v in VS}

def F(L):
    best = 0.0
    for (e, v), w in WTAB.items():
        if 2 * w >= L:
            continue
        f = 4 * w / L - 4 * w * w / L**2
        val = (1 - (1 + e + v) * f) / (1 + e)
        best = max(best, val)
    return best

def J_of(L):
    R2 = (L / pi) ** 2
    return sum(isqrt(int(R2 - p * p)) for p in range(1, int(sqrt(R2)) + 1) if R2 - p * p >= 1)

def bump_bits(delta, R, Lwin):
    best = 0.0
    for n in np.unique(np.geomspace(4, 4000, 80).astype(int)):
        for h in np.geomspace(0.5, max(Lwin / 2 - R, 1.0), 80):
            ab, pb = bump_geometry(R, n, h, m=200)
            if ab <= 0:
                continue
            Hmax = 2 * (delta * pi * R**2 + 2 * pi * R + n * pb) / ab
            x = Hmax / n
            if x < 0.5:
                best = max(best, n * (1 - H2(x)))
    return best

if __name__ == "__main__":
    a = 3 / 8
    Ls = [40, 60, 80, 100, 150, 200, 300, 500, 1000, 2000, 6363]
    tab = {L: (F(L), J_of(L)) for L in Ls}
    print("   L        J      F(L)")
    for L in Ls:
        print(f"{L:5d} {tab[L][1]:9,d}  {tab[L][0]:.4f}")
    print()
    print("alpha   L      J        c0     delta=1/c0-1   bump-bits   cells(largest)")
    for alpha in (0.60, 0.70, 0.80, 0.90, 0.95, 0.99):
        for L in Ls:
            Fl, J = tab[L]
            if Fl <= 0:
                continue
            c0 = alpha / Fl
            if c0 >= 1.0:          # cannot exceed the (conjectured) Polya constant
                continue
            delta = 1 / c0 - 1
            Amax = 4 * pi * c0 * J
            R = min(sqrt(Amax / pi), L / 2)
            bits = bump_bits(delta, 0.9 * R, L)
            print(f"{alpha:.2f} {L:5d} {J:9,d}  {c0:.4f}   {delta:.4f}      {bits:7.1f}    {Amax/a**2:12,.0f}")
            break_after = True
        print()
