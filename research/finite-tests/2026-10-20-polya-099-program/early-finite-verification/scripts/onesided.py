"""One-sided verified inertia: a floating LDL^T plus a rigorous residual bound.

Claim.  Let M be symmetric, delta > 0, and let L (unit lower triangular, possibly
permuted) and block-diagonal D be ANY matrices with || M - delta I - L D L^T || < delta.
Then  n_{<=0}(M) <= n_{<0}(D).
Proof: M - L D L^T = (M - delta I - L D L^T) + delta I > 0, so M > L D L^T, hence every
subspace on which M <= 0 is a subspace on which L D L^T < 0; Sylvester's law gives
n_{<0}(L D L^T) = n_{<0}(D).

Only an upper bound for n_{<=0}(M) is ever needed by the certificates, so no spectral
gap, no exact zero-pivot handling and no rational elimination is required.  The
residual is bounded here with a standard floating-point a priori term
gamma_{n+1} (|M| + |L||D||L^T|) added to the computed residual (row-sum norm).

Demo: the hybrid face-moment matrix of an n x n square of full cells (empty outside).
"""
import numpy as np
import scipy.linalg as sla
from strip import hybrid_block

a = 3 / 8


def assemble_square(n):
    # variables: vertical faces V(i,j) at x=i (i=1..n-1), horizontal H(i,j) at y=j (j=1..n-1)
    idx = {}
    def var(key):
        if key not in idx:
            idx[key] = len(idx)
        return idx[key]
    entries_list = []
    for i in range(n):
        for j in range(n):
            nb = {0: i > 0, 1: i < n - 1, 2: j > 0, 3: j < n - 1}   # neighbour good?
            cos_faces = {e for e, g in nb.items() if g}
            Bk, labels = hybrid_block(a, cos_faces)
            faces = {0: ("V", i, j), 1: ("V", i + 1, j), 2: ("H", i, j), 3: ("H", i, j + 1)}
            ent = []
            for (e, mode) in labels:
                kind, x, y = faces[e]
                boundary = (kind == "V" and (x == 0 or x == n)) or (kind == "H" and (y == 0 or y == n))
                ent.append(None if boundary else var((kind, x, y, mode)))
            entries_list.append((Bk, ent))
    N = len(idx)
    M = np.zeros((N, N))
    for Bk, ent in entries_list:
        for p, ip in enumerate(ent):
            if ip is None:
                continue
            for q, iq in enumerate(ent):
                if iq is None:
                    continue
                M[ip, iq] += Bk[p, q]
    return M


def exact_square_count(side):
    R2 = (side / np.pi) ** 2
    return sum(int(np.floor(np.sqrt(max(R2 - p * p, 0)))) for p in range(1, int(np.sqrt(R2)) + 1) if R2 - p * p >= 1)


def one_sided_count(M, delta):
    Lf, Df, perm = sla.ldl(M - delta * np.eye(len(M)), lower=True)
    R = M - delta * np.eye(len(M)) - Lf @ Df @ Lf.T
    n = len(M)
    u = 2.0 ** -53
    gamma = (n + 1) * u / (1 - (n + 1) * u)
    bound = np.abs(R).sum(1).max() + gamma * (np.abs(M).sum(1).max()
                                              + (np.abs(Lf) @ np.abs(Df) @ np.abs(Lf.T)).sum(1).max())
    ev = np.linalg.eigvalsh(Df)          # D has 1x1 and 2x2 blocks; tiny dense solve
    return int(np.sum(ev < 0)), bound


if __name__ == "__main__":
    for n in (16, 32, 48):
        M = assemble_square(n)
        delta = 1e-9
        cnt, bound = one_sided_count(M, delta)
        exact = exact_square_count(n * a)
        print(f"n={n:3d} vars={len(M):5d}  certified n_<=0(M) <= {cnt:4d}  "
              f"residual bound {bound:.2e} < delta {delta:.0e}: {bound < delta}   exact N_square(1) = {exact}")
