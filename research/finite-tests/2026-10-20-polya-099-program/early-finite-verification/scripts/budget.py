"""Exact checks of the document's scalar constants and a re-optimised loss budget.

Part A reproduces J, alpha and the alpha > 0.99 margin with integer arithmetic.
Part B evaluates the budget when the (1+s)^2 raster factor is removed
(the "raster-free" reduction of the note) and scans (eps, v, L).
"""
from fractions import Fraction as F
from math import isqrt, pi, sqrt
import numpy as np
from scipy.integrate import quad

# ---------- Part A: the document's constants ----------
L = 6363
E = L * L
Pnum = 3141592653589793238462643
D = 10**24
lo = E * D * D // (Pnum + 1) ** 2
hi = E * D * D // Pnum ** 2
assert lo == hi == 4102268, (lo, hi)
J = sum(isqrt(lo - p * p) for p in range(1, isqrt(lo) + 1) if lo - p * p >= 1)
print("J =", J)

eps, v, s, theta = F(1, 1600), F(2, 3), F(1, 640), F(29999, 30000)
Wp = F(298413, 50000)
fp = 4 * Wp / L - 4 * Wp**2 / L**2
alpha = (1 - (1 + eps + v) * fp) * theta / ((1 + eps) * (1 + s) ** 2)
print("alpha =", alpha, float(alpha), "margin:", 100 * alpha.numerator - 99 * alpha.denominator > 0)

def W(eps, v):
    f = lambda t: 1.0 / sqrt(eps + v * np.sin(t) ** 2)
    return sqrt(1 + eps) * quad(f, 0, pi / 2, limit=400)[0]

print("W(document) =", W(1 / 1600, 2 / 3), "< W_+ =", float(Wp))

# loss decomposition of the document
c0 = theta / (1 + s) ** 2
print("loss shares: raster 1-(1+s)^-2 =", float(1 - 1 / (1 + s) ** 2),
      " theta:", float(1 - theta), " eps:", float(1 - 1 / (1 + eps)),
      " collar:", float((1 + eps + v) * fp))

# ---------- Part B: raster-free budget ----------
def collar_factor(eps, v, L):
    w = W(eps, v)
    f = 4 * w / L - 4 * w * w / L**2
    return (1 - (1 + eps + v) * f) / (1 + eps)

def theta_needed(L, target=0.99):
    best = None
    for eps in np.geomspace(1e-5, 2e-2, 60):
        for v in np.linspace(0.05, 3.0, 60):
            cf = collar_factor(eps, v, L)
            if cf <= 0:
                continue
            th = target / cf
            if best is None or th < best[0]:
                best = (th, eps, v, W(eps, v))
    return best

def J_of(L):
    # number of (p,q) >= 1 with p^2+q^2 <= (L/pi)^2, floating (diagnostic only)
    R2 = (L / pi) ** 2
    return sum(isqrt(int(R2 - p * p)) for p in range(1, int(sqrt(R2)) + 1) if R2 - p * p >= 1)

print("\nRaster-free: certified constant c0 = theta must satisfy theta >= 0.99/collar_factor")
print("same (eps,v,L) as document: theta >=", 0.99 / collar_factor(1 / 1600, 2 / 3, 6363))
for Lx in [1000, 1500, 2000, 3000, 4000, 6363, 10000, 20000, 50000]:
    th, e_, v_, w_ = theta_needed(Lx)
    print(f"L={Lx:6d}  J~{J_of(Lx):>12,d}  best theta={th:.6f} (slack {1/th-1:.2e})  eps={e_:.2e} v={v_:.2f} W={w_:.2f}")
