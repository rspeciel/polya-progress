"""Bulk (Bloch) test of the face-moment certificate.

On the infinite lattice of full cells, the assembled form is translation
invariant.  With Bloch phases theta = (t1, t2), a cell's local moment vector is
T(theta) [v; h], where v, h are the K-mode moments of its left and bottom faces,
and the symbol is S(theta) = T^* D T.  For a large region the number of
nonpositive eigenvalues of the assembled matrix is, to leading order,
(#cells) * rho, where

    rho = (2 pi)^{-2} * integral over the Brillouin zone of n_{<=0}(S(theta)).

The continuum value is a^2/(4 pi) (Weyl), and since the certificate only
overcounts, rho >= a^2/(4 pi).  The relative bulk excess

    r = rho / (a^2/(4 pi)) - 1

is the fraction by which every bulk-dominated certificate overshoots Weyl.
"""
import numpy as np
from scipy.optimize import brentq
from facemoments import good_block


def symbol(D, K, t1, t2):
    I = np.eye(K)
    Z = np.zeros((K, K))
    T = np.block([[I, Z], [np.exp(1j * t1) * I, Z], [Z, I], [Z, np.exp(1j * t2) * I]])
    return T.conj().T @ D @ T


def nneg(D, K, t1, t2):
    return int(np.sum(np.linalg.eigvalsh(symbol(D, K, t1, t2)) <= 0))


def lam_min(D, K, t1, t2):
    return np.linalg.eigvalsh(symbol(D, K, t1, t2))[0]


def fermi_area(D, K, a, nphi=48):
    """Area of {lam_min(S) <= 0} by radial root finding on a Gauss grid in phi in [0, pi/4]
    (the symbol has the square's dihedral symmetry)."""
    xg, wg = np.polynomial.legendre.leggauss(nphi)
    phis = (xg + 1) * np.pi / 8
    w = wg * np.pi / 8
    area = 0.0
    for phi, wt in zip(phis, w):
        c, s = np.cos(phi), np.sin(phi)
        f = lambda r: lam_min(D, K, r * c, r * s)
        r0 = brentq(f, 1e-9, 3 * a, xtol=1e-15, rtol=1e-15)
        area += 0.5 * r0 * r0 * wt
    return 8 * area


def scan_other_negative(D, K, n=241):
    """Return the fraction of a coarse BZ grid where n_<=0 >= 2, and the max n_<=0."""
    ts = np.linspace(-np.pi, np.pi, n)
    mx, cnt2 = 0, 0
    for t1 in ts:
        for t2 in ts:
            k = nneg(D, K, t1, t2)
            mx = max(mx, k)
            cnt2 += k >= 2
    return mx, cnt2 / n**2


def bulk_excess(K, a):
    D = good_block(K, a)
    A = fermi_area(D, K, a)
    return A / (np.pi * a * a) - 1.0


if __name__ == "__main__":
    import sys
    a0 = 3 / 8
    for K in (1, 2):
        mx, frac2 = scan_other_negative(good_block(K, a0), K, n=121)
        print(f"K={K}, a=3/8: max n_<=0 over BZ grid = {mx}, fraction with >=2: {frac2}")
    print()
    print(" K      a         relative bulk excess r")
    rows = []
    for K in (1, 2, 3, 4):
        for a in (3 / 8, 3 / 16, 3 / 32, 3 / 64):
            r = bulk_excess(K, a)
            rows.append((K, a, r))
            print(f"{K:2d}  {a:9.6f}   {r: .6e}")
    np.save("bulk_excess.npy", np.array(rows))
