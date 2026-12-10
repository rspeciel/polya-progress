import numpy as np
from math import pi
from menu import F, J_of
from classes import H2, bump_geometry
# (1) rigorous cap: (H_c0) applied to U = (0,L)^2 gives c0 <= L^2/(4 pi J(L)).
for L in (3000, 3400, 3600, 3800, 4000, 4200):
    J = J_of(L); cap = L*L/(4*pi*J)
    print(f"L={L}: J={J:,d}  c0<= {cap:.6f}  F={F(L):.5f}  max alpha = {cap*F(L):.5f}")
# (2) bump estimate inside one Neumann piece of side Lp at the 99% target, half the slack left after cut allowance
def best(delta, Lp):
    b = (0, None)
    for R in np.linspace(0.1*Lp, 0.48*Lp, 12):
        for n in np.unique(np.geomspace(8, 3000, 120).astype(int)):
            for h in np.geomspace(0.5, Lp/2 - R, 120):
                ab, pb = bump_geometry(R, n, h, m=200)
                if ab <= 0: continue
                Hmax = 2*(delta*pi*R**2 + 2*pi*R + n*pb)/ab
                x = Hmax/n
                if x < 0.5:
                    bits = n*(1-H2(x))
                    if bits > b[0]: b = (bits, (R, n, h))
    return b
for Lp in (2700, 4000):
    bits, par = best(3.16e-3/2, Lp)
    print(f"piece side {Lp}: log2(#piece classes) >= {bits:.1f} (~10^{bits*np.log10(2):.1f}), R,n,h = {par}")
