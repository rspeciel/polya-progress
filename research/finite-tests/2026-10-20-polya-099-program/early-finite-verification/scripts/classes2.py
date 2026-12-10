"""Same estimate as classes.py, with members constrained to the actual family:
total area of the all-bumps member <= A_c and radius R + h <= L/2 (fits in an L-square)."""
import numpy as np
from classes import H2, bump_geometry

A_c, L = 40460906.937, 6363

def best(delta, Rs):
    bestv = (0, None)
    for R in Rs:
        for n in np.unique(np.geomspace(8, 6000, 160).astype(int)):
            for h in np.geomspace(0.5, L / 2 - R, 160):
                ab, pb = bump_geometry(R, n, h, m=200)
                if ab <= 0 or np.pi * R**2 + n * ab > A_c:
                    continue
                P_cup = 2 * np.pi * R + n * pb
                Hmax = 2 * (delta * np.pi * R**2 + P_cup) / ab
                x = Hmax / n
                if x < 0.5:
                    bits = n * (1 - H2(x))
                    if bits > bestv[0]:
                        bestv = (bits, (R, n, h, x, 2 * np.pi * R / n))
    return bestv

Rs = np.linspace(1000, 3100, 22)
for name, delta in [("document  (delta=3.3e-5)", 1 / 0.9999666666 - 1), ("raster-free (delta=3.16e-3)", 3.16e-3)]:
    bits, (R, n, h, x, w) = best(delta, Rs)
    print(f"{name}: log2 >= {bits:.1f} (~10^{bits*np.log10(2):.1f})  R={R:.0f} n={n} h={h:.1f} width={w:.1f} Hmax/n={x:.3f}")
