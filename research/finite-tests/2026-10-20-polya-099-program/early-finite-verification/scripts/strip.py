"""Boundary-layer test: periodic-in-y strips of coarse cells.

Column m = 0..M-1 has a type 'good' or 'bad'.  Faces beyond the strip are empty
(all moments zero).  Good cells use the hybrid block D_I = (C_{-1}[I,I])^{-1},
retaining all four means and the first cosine moment on faces whose neighbour
is good.  Bad cells carry a 4x4 block on their means (several templates below).

For Bloch phase t in y, the strip matrix S(t) is Hermitian.  The number of
nonpositive eigenvalues per unit length of strip is
    (1/a) (1/2pi) * sum_k |{t in [-pi,pi] : lambda_k(t) <= 0}|,
computed by root finding on each eigenvalue branch.

The exact Dirichlet strip of width w has count per unit length
    (1/pi) sum_{n >= 1, n pi < w} sqrt(1 - (n pi / w)^2) ,
which is w/(4pi) - 2/(4pi) + (oscillation).
"""
import numpy as np
from scipy.optimize import brentq
from facemoments import compliance

A = 3 / 8


def hybrid_block(a, cos_faces):
    """cos_faces: subset of {0:L,1:R,2:B,3:T} on which the first cosine is retained.
    Returns (block, list of (face, mode)) in retained order."""
    C = compliance(2, -a * a)
    idx, labels = [], []
    for e in range(4):
        idx.append(e * 2 + 0); labels.append((e, 0))
        if e in cos_faces:
            idx.append(e * 2 + 1); labels.append((e, 1))
    Csub = C[np.ix_(idx, idx)]
    return np.linalg.inv(Csub), labels


def four_mean_P(b0, b1, b2):
    g0 = 0.5 * np.ones(4); g2 = 0.5 * np.array([1, 1, -1, -1])
    P0, P2 = np.outer(g0, g0), np.outer(g2, g2)
    return b0 * P0 + b1 * (np.eye(4) - P0 - P2) + b2 * P2


B_DAGGER = four_mean_P(585 / 23383, 767 / 6700, 9 * 585 / 23383)


def bad_block(kind, f, a=A):
    """4x4 lower block on the means [L,R,B,T] of a bad cell with occupancy f."""
    if kind == "Bdagger":
        return B_DAGGER
    if kind == "area":              # occupied-area bound, isotropic 1/(52 f)
        return np.eye(4) / (52 * f)
    if kind == "best_doc":          # max{b, 1/(52 f)} I or B^dagger, whichever the doc's default picks
        return B_DAGGER if f > 1 / 3 else np.eye(4) * max(585 / 23383, 1 / (52 * f))
    if kind == "gram":              # missing-region refinement, Z = [0,(1-f)a] x [0,a]
        return gram_block(f, a)
    raise ValueError(kind)


def gram_block(f, a=A):
    """D_{-1} + (pi^2/a^2 - 1) D G_Z D for Z = {x < (1-f) a} (straight cut parallel to L).
    v_mu = sum_e g_e phi_e with phi_L = -cos(a-x)/sin a, phi_R = -cos x/sin a,
    phi_B = -cos(a-y)/sin a, phi_T = -cos y/sin a and g = D mu."""
    D = np.linalg.inv(compliance(1, -a * a))
    z = (1 - f) * a
    n = 4000
    xs = (np.arange(n) + 0.5) / n * z           # midpoint rule in x on [0,z]
    ys = (np.arange(n) + 0.5) / n * a
    sa = np.sin(a)
    px = np.stack([-np.cos(a - xs) / sa, -np.cos(xs) / sa])       # L, R profiles in x
    py = np.stack([-np.cos(a - ys) / sa, -np.cos(ys) / sa])       # B, T profiles in y
    dx, dy = z / n, a / n
    G = np.zeros((4, 4))
    # integrals of products over Z = [0,z] x [0,a]
    Ix = lambda u, w: np.sum(u * w) * dx
    Iy = lambda u, w: np.sum(u * w) * dy
    onex, oney = np.ones(n), np.ones(n)
    prof = [(px[0], oney), (px[1], oney), (onex, py[0]), (onex, py[1])]
    for i in range(4):
        for j in range(4):
            G[i, j] = Ix(prof[i][0], prof[j][0]) * Iy(prof[i][1], prof[j][1])
    return D + (np.pi**2 / a**2 - 1) * D @ G @ D


def build(types, a=A, bad_kind="Bdagger", f=0.5, release_bad=False):
    """Return a function t -> Hermitian strip matrix."""
    M = len(types)
    good = [tp == "good" for tp in types]
    # variables: vertical faces V_m, m = 1..M-1 (V_0, V_M empty); horizontal faces H_m.
    var = {}
    def add(key):
        var[key] = len(var)
    for m in range(1, M):
        add(("V", m, 0))
        if good[m - 1] and good[m]:
            add(("V", m, 1))
    for m in range(M):
        if not (release_bad and not good[m]):
            add(("H", m, 0))
            if good[m]:
                add(("H", m, 1))
    nv = len(var)
    blocks = []
    for m in range(M):
        # face keys and phases for L,R,B,T of cell m
        faces = [("V", m), ("V", m + 1), ("H", m), ("H", m)]
        phase_T = True
        if good[m]:
            cos_faces = {2, 3}
            if m - 1 >= 0 and good[m - 1]:
                cos_faces.add(0)
            if m + 1 < M and good[m + 1]:
                cos_faces.add(1)
            Bk, labels = hybrid_block(a, cos_faces)
        else:
            Bk = bad_block(bad_kind, f, a)
            labels = [(0, 0), (1, 0), (2, 0), (3, 0)]
            if release_bad:
                # Schur complement onto L,R (B,T private and minimised out)
                keep, drop = [0, 1], [2, 3]
                S = Bk[np.ix_(keep, keep)] - Bk[np.ix_(keep, drop)] @ np.linalg.solve(
                    Bk[np.ix_(drop, drop)], Bk[np.ix_(drop, keep)])
                Bk, labels = S, [(0, 0), (1, 0)]
        entries = []
        for (e, mode) in labels:
            kind, pos = faces[e]
            key = (kind, pos, mode)
            if kind == "V" and (pos == 0 or pos == M):
                entries.append(None)            # empty neighbour: moment is zero
                continue
            entries.append((var[key], e == 3))  # top face carries the Bloch phase
        blocks.append((Bk, entries))

    A0 = np.zeros((nv, nv), dtype=complex)
    A1 = np.zeros((nv, nv), dtype=complex)   # coefficient of e^{it}: row unphased, column phased
    for Bk, entries in blocks:
        for i, ei in enumerate(entries):
            if ei is None:
                continue
            for j, ej in enumerate(entries):
                if ej is None:
                    continue
                if ei[1] == ej[1]:
                    A0[ei[0], ej[0]] += Bk[i, j]
                elif ej[1]:
                    A1[ei[0], ej[0]] += Bk[i, j]
    def S_of(t):
        ph = np.exp(1j * t)
        return A0 + ph * A1 + np.conj(ph) * A1.conj().T
    return S_of


def count_per_length(S_of, a=A):
    ev0 = np.linalg.eigvalsh(S_of(0.0))
    evpi = np.linalg.eigvalsh(S_of(np.pi))
    total = 0.0
    for k in np.nonzero(ev0 <= 0)[0]:
        g = lambda t: np.linalg.eigvalsh(S_of(t))[k]
        if evpi[k] <= 0:
            total += 2 * np.pi
        else:
            total += 2 * brentq(g, 0.0, np.pi, xtol=1e-13)
    return total / (2 * np.pi) / a


def exact_strip(w):
    n = np.arange(1, int(w / np.pi) + 1)
    n = n[n * np.pi < w]
    return np.sum(np.sqrt(1 - (n * np.pi / w) ** 2)) / np.pi


if __name__ == "__main__":
    a = A
    print("(i) good strip, empty faces on both sides (cell-face Dirichlet)")
    out = []
    for M in range(40, 241, 20):
        c = count_per_length(build(["good"] * M), a)
        ex = exact_strip(M * a)
        # boundary coefficient per side: count = w/4pi - kappa*2/(4pi)  => kappa_eff
        kap = (M * a / (4 * np.pi) - c) * 4 * np.pi / 2
        kap_ex = (M * a / (4 * np.pi) - ex) * 4 * np.pi / 2
        out.append((M, c, ex))
        print(f"M={M:4d} w={M*a:7.2f} disc={c:.6f} exact={ex:.6f} diff*4pi/2={(c-ex)*4*np.pi/2: .5f}")
    np.save("strip_empty.npy", np.array(out))
