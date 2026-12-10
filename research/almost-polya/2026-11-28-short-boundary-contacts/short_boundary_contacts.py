#!/usr/bin/env python3
"""Exact certificate for the short-contact weighted Faber--Krahn estimate.

Run: python short_boundary_contacts.py
Dependencies: Python 3.9+, numpy, scipy.
The only floating-point calculations in the certificate are used to propose
positive test vectors. Every successful test is checked by integer arithmetic.
The continuum mass bound at G is an inherited input, not certified by
this program; see short_boundary_contacts.tex for the analytic argument.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial, lcm
import numpy as np
from scipy.linalg import solve

G, V, ALPHA = F(7200, 718301), F(9, 799), F(10027, 10000)
E = G + F(1, 10**7)
PI_L, PI_U = F(3141592653, 10**9), F(3141592654, 10**9)
J_L = F(38317, 10000)
MASS_L = 1257
Q, R, N, H = 2**48, 256, 200, 10**9
INF = N + 1  # sentinel; all finite interval endpoints are at most 12
ETA, FAR0 = F(1, 10**14), F(2, 10**14)
MARGIN = F(1, 10**4)


def require(condition, message):
    # Unlike assert, this check is not disabled by python -O.
    if not condition:
        raise RuntimeError(message)


def ceilq(x):
    return -((-x.numerator) // x.denominator)


def check_constants():
    def atan_bounds(q):
        x = F(1, q)
        lower = sum((-1)**k * x**(2*k+1)/(2*k+1) for k in range(16))
        return lower, lower + x**33/33

    aL, aU = atan_bounds(5)
    bL, bU = atan_bounds(239)
    require(PI_L < 16*aL - 4*bU < 16*aU - 4*bL < PI_U, 'pi enclosure')
    t = J_L**2 / 4
    require(t < 4, 'Bessel series range')
    require(F(1, 2)-t/6+t*t/48-t**3/720 > 0, 'Bessel monotonicity')
    require(sum((-1)**k*t**k/F(factorial(k)*factorial(k+1))
                for k in range(10)) > 0, 'Bessel positivity')
    budget = 4*PI_U/G
    # Scaling the inherited continuum bound to E gives M > 1256.
    require(MASS_L*h(G)**2/h(E)**2 > 1256, 'raised-cutoff mass bound')
    require(budget < 1300 and budget < ALPHA*1256, 'corner/interior coverage')
    require(ALPHA*F(1256, 2)+25*25 > budget, 'one-side coverage')
    require(ALPHA*F(1256, 4)+25*38 > budget, 'two-side coverage')
    require(2*(PI_U/(2*22999))**2 < E-G, 'localization error')


def h(e):
    return (e+V)/(1-e/6)-V


def good(B, e):
    budget = (4*PI_U/G-25*B)/ALPHA
    return max(MASS_L*h(G)**2/h(e)**2,
               PI_L*J_L**2*V/(h(e)+V)**2) >= budget


def gap(B):
    lo, hi = 1000000, 4000000
    require(good(B, F(lo, 10**8)) and not good(B, F(hi, 10**8)), 'gap bracket')
    while hi-lo > 1:
        mid = (lo+hi)//2
        if good(B, F(mid, 10**8)):
            lo = mid
        else:
            hi = mid
    e = F(lo, 10**8)
    require(e > E and good(B, e), f'gap B={B}')
    return e


D = 4-E
A = 1/(2*D)
RSTEP = F(1, 2)+4*A
C0 = int(A*Q)
HI, LO = divmod(C0, 2**24)


def mulfix(x):
    """Exactly floor(C0*x/Q), using 24-bit pieces to avoid overflow."""
    xh, xl = x >> 24, x & ((1 << 24)-1)
    return HI*xh + ((HI*xl+LO*xh+((LO*xl) >> 24)) >> 24)


def neighbours(x):
    """Axial adjacency on the symmetric quadrant of [-R,R]^2."""
    y = np.zeros_like(x)
    y[1:, :] += x[:-1, :]
    y[:-1, :] += x[1:, :]
    y[0, :] += x[1, :]
    y[:, 1:] += x[:, :-1]
    y[:, :-1] += x[:, 1:]
    y[:, 0] += x[:, 1]
    return y


def kernel_bounds(gamma, m, S, T):
    delta = gamma-E
    c = 2*(4+delta)/delta
    err = A*(F(54*m*(m-1), 2*Q)+m*ETA+c*(F(54*m, Q)+ETA))
    bS, bT = A*H/Q, A*H*c/Q
    den = lcm(bS.denominator, bT.denominator)
    # Python integers (object dtype) for the exact rational conversion.
    L = ((S.astype(object)*int(den*bS)+T.astype(object)*int(den*bT))//den)
    require(int(L.min()) >= 0 and int(L.max())+1+ceilq(H*err) < 2**61,
            'kernel conversion overflow')
    L = L.astype(np.int64)
    U = L+1+ceilq(H*err)
    fl = np.maximum(0, L[:, 0]-U[:, 2])
    fu = U[:, 0]-L[:, 2]
    cross = np.maximum(0, U[:N, :N]-L[2:N+2, :N]
                       -L[:N, 2:N+2]+U[2:N+2, 2:N+2])
    return fl, fu, cross, ceilq(H*A*(m+c)*FAR0)


def kernels_for_all(gamma):
    m = {B: int(F(76, 5)/e) for B, e in gamma.items()}
    require(max(m.values()) <= 1600 and min(m.values()) > 0, 'walk lengths')
    require(len(set(m.values())) == len(m), 'distinct walk lengths')
    require(RSTEP**1600 < 9, 'walk mass')
    require(RSTEP+A/20 < F(126, 125), 'exponential moment')
    require(4*1600*F(4, 5)**(R+1)*F(126, 125)**1600 < ETA, 'box error')
    require(F(4, 5)**N*F(126, 125)**1600 < FAR0, 'far endpoint error')
    require(1600*9*Q < 2**63, 'walk sum overflow')
    # x <= 36 Q in mulfix; bound each intermediate 24-bit product.
    require(36*Q < 2**63 and HI*36*2**24 < 2**63 and
            HI*(2**24-1)+LO*36*2**24+(LO*(2**24-1)//2**24) < 2**63,
            'fixed-point multiplication overflow')
    P = np.zeros((R+1, R+1), dtype=np.int64)
    P[0, 0] = Q
    S = np.zeros_like(P)
    index = {k: B for B, k in m.items()}
    kernels = {}
    for k in range(max(index)+1):
        if k in index:
            B = index[k]
            kernels[B] = kernel_bounds(gamma[B], k, S[:N+2, :N+2], P[:N+2, :N+2])
        if k < max(index):
            S += P
            P = (P >> 1)+mulfix(neighbours(P))
    return kernels, m


DIAG = ceilq(-(3-E)*H)


def cert(Z):
    """Certify Z/H + MARGIN*Id < 0 via an exact positive-vector test."""
    Z = Z + int(H*MARGIN)*np.eye(len(Z), dtype=np.int64)
    require(np.array_equal(Z, Z.T), 'matrix symmetry')
    require(np.abs(Z).max() < 4*H, 'matrix bound')
    require(np.all(Z[~np.eye(len(Z), dtype=bool)] >= 0), 'off-diagonal sign')
    try:
        x = solve(-Z.astype(float)/H, np.ones(len(Z)), assume_a='pos', check_finite=False)
    except (np.linalg.LinAlgError, ValueError):
        return False
    if not np.all(np.isfinite(x)) or not np.all(x > 0):
        return False
    xi = np.maximum(1, np.rint(10**7*(x/x.max()))).astype(np.int64)
    require(0 < xi.min() and xi.max() <= 10**7, 'test vector bound')
    require(len(Z)*4*H*10**7 < 2**63, 'matrix product overflow')
    return bool(np.all(Z @ xi < 0))


def check_single(B, kernel):
    _, fu, _, _ = kernel
    dist = abs(np.arange(B)[:, None]-np.arange(B))
    Z = fu[dist]+H*(dist == 1)+DIAG*np.eye(B, dtype=np.int64)
    require(cert(Z), f'single side failed: B={B}')


# Each bin (a,b,k) specifies k occupied positions in (a,b].
def intervals(bins):
    low, high = [], []
    for a, b, k in bins:
        low.extend(range(a+1, a+k+1))
        high.extend(range(b-k+1, b+1) if b != INF else [INF]*k)
    require(all(x < INF for x in low), 'lower endpoint exceeds sentinel')
    return tuple(low), tuple(high)


def split(bins, c):
    for i, (a, b, k) in enumerate(bins):
        if a < c < b:
            lower = max(0, k-(b-c)) if b != INF else 0
            upper = min(k, c-a)
            return [bins[:i]+((a, c, j), (c, b, k-j))+bins[i+1:]
                    for j in range(lower, upper+1)]
    return [bins]


def check_adjacent(B, kernel):
    fl, fu, C, far = kernel

    @lru_cache(None)
    def cross(a, b, c, d):
        z = 0
        if a <= N and c <= N:
            z = int(C[a-1:min(b, N), c-1:min(d, N)].max())
        if b == INF or d == INF:
            z = max(z, far)
        return z

    @lru_cache(None)
    def side(bins):
        low, high = intervals(bins)
        k = len(low)
        L, U = np.array(low), np.array(high)
        rank = abs(np.arange(k)[:, None]-np.arange(k))
        dist = np.maximum(rank, np.maximum(L[:, None]-U, L-U[:, None]))
        Z = fu[dist]+H*(dist == 1)+DIAG*np.eye(k, dtype=np.int64)
        mask = (U[:, None] < INF) & (U < INF)
        Z[mask] -= fl[(U[:, None]+U)[mask]]
        return Z, low, high

    nodes = leaves = maxdepth = 0

    def rec(b1, b2, depth):
        nonlocal nodes, leaves, maxdepth
        nodes += 1
        X, l, h = side(b1)
        Y, p, q = side(b2)
        Cb = np.array([[cross(a, b, c, d) for c, d in zip(p, q)]
                       for a, b in zip(l, h)], dtype=np.int64)
        Z = np.block([[X, Cb], [Cb.T, Y]])
        if cert(Z):
            leaves += 1
            maxdepth = max(maxdepth, depth)
            return True
        if depth == 4:
            return False
        c = (12, 6)[depth//2]
        if depth % 2 == 0:
            return all(rec(t, b2, depth+1) for t in split(b1, c))
        return all(rec(b1, t, depth+1) for t in split(b2, c))

    for k in range(1, B//2+1):
        require(rec(((0, INF, k),), ((0, INF, B-k),), 0),
                f'adjacent sides failed: B={B}, k={k}')
    return nodes, leaves, maxdepth


def main():
    check_constants()
    gamma = {B: gap(B) for B in range(1, 38)}
    kernels, m = kernels_for_all(gamma)
    print(f'Walk lengths: {min(m.values())}--{max(m.values())}', flush=True)
    for B in range(1, 25):
        check_single(B, kernels[B])
    print('Single-side tests: 24 / 24', flush=True)
    stats = []
    for B in range(2, 38):
        stat = check_adjacent(B, kernels[B])
        stats.append(stat)
        print(f'B={B:2d}  gap={int(gamma[B]*10**8)}/10^8  '
              f'nodes={stat[0]:4d}  leaves={stat[1]:4d}  depth={stat[2]}', flush=True)
    print('Adjacent-side totals: 36 / 36')
    print(f'{sum(x[0] for x in stats)} nodes; {sum(x[1] for x in stats)} certified '
          f'leaves; maximum depth {max(x[2] for x in stats)}')
    print('PASS: uniform Schur margin at least 1/10000.')


if __name__ == '__main__':
    main()
