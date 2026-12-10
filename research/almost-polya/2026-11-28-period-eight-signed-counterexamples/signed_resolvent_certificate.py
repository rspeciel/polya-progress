#!/usr/bin/env python3
"""Certificate for the disk counterexample to the period-eight signed bound.
Requires Python 3 and NumPy; assumes correctly rounded IEEE-754 binary64
arithmetic (round-to-nearest, no flush-to-zero). Run directly, no input files.
No numerical eigenvalue calculations or special-function libraries are used.
"""
from fractions import Fraction as Q
from itertools import product
from math import factorial
import numpy as np

A = Q(117, 200)
E = Q(9999, 10000)
PL = Q(314159265358979323846, 10**20)
PU = PL + Q(1, 10**20)
N = 256
S = 10**9
Z = 10**12
ENERGY = int(S*E)
CUTOFF = 4*S


def atan_bounds(q, n=32):
    assert n % 2 == 0
    z = Q(1, q)
    s = sum(((-1)**k*z**(2*k+1)/ (2*k+1) for k in range(n)), Q(0))
    return s, s + z**(2*n+1)/(2*n+1)


def verify_constants():
    l5, u5 = atan_bounds(5)
    l239, u239 = atan_bounds(239)
    assert PL < 16*l5 - 4*u239
    assert 16*u5 - 4*l239 < PU
    assert Q(616850275, S) < PL**2/16
    assert PU**2/16 < Q(616850276, S)
    # Embedded disk, and area inside the interval of Conjecture 1.
    assert 4*A < PL
    # j_{0,1} < 5/2: alternating J_0(5/2) series is negative.
    z = Q(25, 16)
    upper = sum(((-z)**k / factorial(k)**2 for k in range(7)), Q(0))
    assert upper < 0 and z < 8**2
    assert PU*Q(25, 4) < 64*E*A
    assert Q(10032, 10000)*A < E
    # Second eigenvalue of the enclosing square exceeds E.
    assert 5*PL**3 > 256*A*E


def moment_bounds(q):
    if q == 0:
        return 1-A, 1-A
    zl, zu = PL*A*q, PU*A*q
    lower = upper = Q(0)
    for k in range(61):
        den = factorial(k)*factorial(k+1)
        lo, hi = zl**k/den, zu**k/den
        if k % 2:
            lower -= hi
            upper -= lo
        else:
            lower += lo
            upper += hi
    # The tail begins with the negative term k=61.
    assert zu < 62*63
    lower -= zu**61/(factorial(61)*factorial(62))
    return -A*upper, -A*lower


def dn(x):
    return np.nextafter(x, -np.inf)


def up(x):
    return np.nextafter(x, np.inf)


def interval_mul(l, h, L, H):
    a, b, c, d = l*L, l*H, h*L, h*H
    return (dn(np.minimum(np.minimum(a,b), np.minimum(c,d))),
            up(np.maximum(np.maximum(a,b), np.maximum(c,d))))


def inertia_interval(lo, hi):
    """Return certified positive index; -1 if a pivot sign is unresolved."""
    n, d, _ = lo.shape
    cnt = np.zeros(n, np.int16)
    valid = np.ones(n, bool)
    rows = np.arange(n)
    for k in range(d):
        dl = np.diagonal(lo, axis1=1, axis2=2)[:, k:]
        dh = np.diagonal(hi, axis1=1, axis2=2)[:, k:]
        p = k + np.argmax(np.maximum(dl, -dh), axis=1)
        for m in (lo, hi):
            tmp = m[:, k, :].copy()
            m[:, k, :] = m[rows, p, :]
            m[rows, p, :] = tmp
            tmp = m[:, :, k].copy()
            m[:, :, k] = m[rows, :, p]
            m[rows, :, p] = tmp
        l, h = lo[:, k, k].copy(), hi[:, k, k].copy()
        valid &= (l > 0) | (h < 0)
        cnt += (l > 0)
        if k+1 == d:
            break
        # Failed matrices are never counted as certified.
        l[~valid] = 1
        h[~valid] = 1
        lo[~valid, k+1:, k:] = 0
        hi[~valid, k+1:, k:] = 0
        rl, rh = dn(1/h), up(1/l)
        al, ah = lo[:, k+1:, k], hi[:, k+1:, k]
        tl, th = interval_mul(al, ah, rl[:, None], rh[:, None])
        ql, qh = interval_mul(tl[:, :, None], th[:, :, None],
                              al[:, None, :], ah[:, None, :])
        lo[:, k+1:, k+1:] = dn(lo[:, k+1:, k+1:] - qh)
        hi[:, k+1:, k+1:] = up(hi[:, k+1:, k+1:] - ql)
        assert np.all(np.isfinite(lo)) and np.all(np.isfinite(hi))
    return np.where(valid, cnt, -1)


def main():
    verify_constants()
    assert np.finfo(np.float64).nmant == 52
    # The largest possible squared label difference is 72.
    ml, mu = {}, {}
    for q in range(73):
        lo, hi = moment_bounds(q)
        ml[q] = lo*Z // 1
        mu[q] = -((-hi*Z) // 1)
        assert max(abs(ml[q]), abs(mu[q])) < 2**53

    x, y = np.meshgrid(np.arange(N, dtype=np.int64),
                       np.arange(N, dtype=np.int64), indexing='ij')
    lo = np.stack([x.ravel(), y.ravel()], axis=1)
    ns = np.array(list(product(range(-3, 4), repeat=2)), dtype=np.int64)
    l = lo[:, None, :] + 2*N*ns
    h = l + 1
    ql = np.where(l*h <= 0, 0, np.minimum(l*l, h*h)).sum(-1)
    qh = np.maximum(l*l, h*h).sum(-1)
    den = (2*N)**2
    # Explicit bound preventing int64 overflow in endpoint arithmetic.
    assert int(qh.max())*616850276 + den-1 < 2**63
    L = ql*616850275 // den
    H = (qh*616850276 + den-1) // den
    pm, act = L <= ENERGY, H < CUTOFF
    keys, inv = np.unique(np.concatenate([pm, act], axis=1),
                          axis=0, return_inverse=True)
    out = np.zeros(N*N, np.int8)
    maxdim = 0
    for k, key in enumerate(keys):
        idx = np.flatnonzero(inv == k)
        p, v = ns[key[:len(ns)]], ns[key[len(ns):]]
        s, d = len(p), len(p)+len(v)
        maxdim = max(maxdim, d)
        qA = ((p[:, None, :] - p[None, :, :])**2).sum(-1)
        qB = ((v[:, None, :] - p[None, :, :])**2).sum(-1)
        al, ah = np.vectorize(ml.__getitem__)(qA), np.vectorize(mu.__getitem__)(qA)
        bl, bh = np.vectorize(ml.__getitem__)(qB), np.vectorize(mu.__getitem__)(qB)
        lower, upper = np.zeros((d, d)), np.zeros((d, d))
        ii = np.arange(s, d)
        lower[:s, :s], upper[:s, :s] = dn(al/float(Z)), up(ah/float(Z))
        lower[s:, :s], upper[s:, :s] = dn(bl/float(Z)), up(bh/float(Z))
        lower[:s, s:], upper[:s, s:] = lower[s:, :s].T, upper[s:, :s].T
        h = H[np.ix_(idx, key[len(ns):])]
        assert np.all(h < CUTOFF)
        assert max(abs(ENERGY-int(h.min())), abs(ENERGY-int(h.max())))*S < 2**63
        dd = ((ENERGY-h)*S) // (CUTOFF-h)
        assert np.max(np.abs(dd)) < 2**53
        parts = np.array_split(np.arange(len(idx)), max(1, (len(idx)+511)//512))
        for part in parts:
            lm = np.broadcast_to(lower, (len(part), d, d)).copy()
            hm = np.broadcast_to(upper, (len(part), d, d)).copy()
            lm[:, ii, ii], hm[:, ii, ii] = dn(dd[part]/float(S)), up(dd[part]/float(S))
            cnt = inertia_interval(lm, hm)
            assert np.all(cnt >= s)
            out[idx[part]] = cnt-s
    values, counts = np.unique(out, return_counts=True)
    histogram = dict(zip(values.tolist(), counts.tolist()))
    certificate = Q(int(out.sum()), N*N)
    print('Certified lower-index histogram:', histogram)
    print('Maximum block order:', maxdim)
    print('Certified mean positive index:', certificate)
    assert histogram == {2: 323, 3: 65213}
    assert maxdim == 28
    assert certificate == Q(196285, 65536)
    for alpha in (Q(10031,10000), Q(10032,10000)):
        margin = certificate - 16*alpha*A/PL
        assert margin > 0
        print(f'alpha={float(alpha):.4f}: certified margin (approx.) = {float(margin):.10f}')
    print('Both signed bounds are false.')


if __name__ == '__main__':
    main()
