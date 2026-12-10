"""Lower estimate for the number of certificate classes forced by boundary bumps on one disk.

Members: U_sigma = {r < R + h sum_k sigma_k b(n(phi - phi_k)/(2pi))}, sigma in {0,1}^n,
b(t) = cos^2(pi t) on |t| <= 1/2.  A cellwise (or monotone-cover) class certificate
containing U_sigma and U_sigma' must certify an upper bound for the union, so with a
two-term Weyl count 4 pi N(U) ~ |U| - P(U) for the union:

    theta (|U_cup| - P(U_cup)) <= min(|U_sigma|, |U_sigma'|).

Since |U_cup| - min >= (H/2) * bump area (H = Hamming distance), the class has
Hamming diameter <= H_max = 2 (delta*min + P_cup) / bump_area, delta = 1/theta - 1.
Classes >= 2^n / V(n, H_max) >= 2^{n (1 - H2(H_max/n))} when H_max/n < 1/2.
The perimeter of U_cup is bounded by the all-bumps perimeter (exact arc length).
"""
import numpy as np
from scipy.special import xlogy

def H2(p):
    return -(xlogy(p, p) + xlogy(1 - p, 1 - p)) / np.log(2)

def bump_geometry(R, n, h, m=4000):
    t = (np.arange(m) + 0.5) / m - 0.5
    b = np.cos(np.pi * t) ** 2
    dphi = 2 * np.pi / n
    phi = t * dphi
    r = R + h * b
    # area of one bump region beyond the circle
    area = 0.5 * np.sum(r**2 - R**2) * dphi / m
    # arc length over one bump sector, minus the circle's arc
    drdphi = np.gradient(r, phi)
    arc = np.sum(np.sqrt(r**2 + drdphi**2)) * dphi / m
    return area, arc - R * dphi

def best(R, delta):
    bestv = (0, None)
    for n in np.unique(np.geomspace(8, 20000, 400).astype(int)):
        for h in np.geomspace(0.5, R / 2, 300):
            ab, pb = bump_geometry(R, n, h, m=400)
            if ab <= 0:
                continue
            P_cup = 2 * np.pi * R + n * pb
            Hmax = 2 * (delta * np.pi * R**2 + P_cup) / ab
            x = Hmax / n
            if x < 0.5:
                bits = n * (1 - H2(x))
                if bits > bestv[0]:
                    bestv = (bits, (n, h, x, 2 * np.pi * R / n))
    return bestv

if __name__ == "__main__":
    A_c = 40460906.937
    R = np.sqrt(A_c / np.pi)
    for name, delta in [("document, delta = 1/theta - 1 = 3.3e-5", 1 / 0.9999666666 - 1),
                        ("raster-free, delta = 3.16e-3", 3.16e-3)]:
        bits, (n, h, x, w) = best(R, delta)
        print(f"{name}: log2(#classes) >= {bits:.1f}  (~10^{bits*np.log10(2):.1f})"
              f"   n = {n}, bump height = {h:.1f}, bump width = {w:.1f}, H_max/n = {x:.3f}")
