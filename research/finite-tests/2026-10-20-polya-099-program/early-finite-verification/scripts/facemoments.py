"""Face-moment local blocks of the Polya-99 program, with K cosine modes per face.

A square cell of side a has faces L (x=0), R (x=a), B (y=0), T (y=a).  On each
face we use the normalised modes c_0 = 1, c_l = sqrt(2) cos(pi l t / a), with t
the global coordinate along the face (y on vertical faces, x on horizontal ones),
so moments are shared between neighbouring cells without sign changes.

C(kt) is the dimensionless compliance at kt = kappa a^2 (the document's formulas):
  same face        delta_{lj} coth(r_l)/r_l,   r_l^2 = pi^2 l^2 + kt
  opposite faces   delta_{lj} csch(r_l)/r_l
  vertical e, mode l / horizontal f, mode j:  N_l N_j (-1)^{e j + f l} / (pi^2(l^2+j^2)+kt)
and D = C^{-1} is the exact fixed-moment minimum of q + kappa ||u||^2.
Ordering of local moments: [L modes, R modes, B modes, T modes].
"""
import numpy as np


def _coth_over(r):
    return (np.cosh(r) / np.sinh(r) / r).real


def _csch_over(r):
    return (1.0 / np.sinh(r) / r).real


def compliance(K, kt):
    N = np.array([1.0] + [np.sqrt(2.0)] * (K - 1))
    C = np.zeros((4 * K, 4 * K))
    for l in range(K):
        r = np.sqrt(complex(np.pi**2 * l * l + kt))
        same, opp = _coth_over(r), _csch_over(r)
        for e in range(4):
            C[e * K + l, e * K + l] = same
        for e1, e2 in [(0, 1), (1, 0), (2, 3), (3, 2)]:
            C[e1 * K + l, e2 * K + l] = opp
    for l in range(K):          # mode on a vertical face
        for j in range(K):      # mode on a horizontal face
            val = N[l] * N[j] / (np.pi**2 * (l * l + j * j) + kt)
            for e in (0, 1):
                for f in (0, 1):
                    sgn = (-1) ** (e * j + f * l)
                    C[e * K + l, (2 + f) * K + j] = sgn * val
                    C[(2 + f) * K + j, e * K + l] = sgn * val
    return C


def good_block(K, a):
    """Lower block for q - ||u||^2 on a full cell (kappa = -1)."""
    return np.linalg.inv(compliance(K, -a * a))


def doc_four_mean(a):
    """The document's closed form d0 P0 + d1 P1 + d2 P2 at kappa = -1."""
    x = a / 2
    t = x / np.tan(x)
    d0, d1, d2 = -2 * x * x / (1 + t), 2 * t, 2 * x * x / (1 - t)
    g0 = 0.5 * np.ones(4)
    g2 = 0.5 * np.array([1, 1, -1, -1])
    P0, P2 = np.outer(g0, g0), np.outer(g2, g2)
    P1 = np.eye(4) - P0 - P2
    return d0 * P0 + d1 * P1 + d2 * P2


if __name__ == "__main__":
    a = 3 / 8
    D1 = good_block(1, a)
    print("max |C^{-1} - document D_{-1}| for K=1:", np.abs(D1 - doc_four_mean(a)).max())
    for K in (1, 2, 3):
        ev = np.linalg.eigvalsh(good_block(K, a))
        print(f"K={K}: eigenvalues of D_-1 =", np.round(ev, 5))
