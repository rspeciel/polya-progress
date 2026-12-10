import numpy as np
from fractions import Fraction as F
from numba import njit

g = 1024
units = 128
scale = 10**8

def ceilfrac(x):
    return -(-x.numerator // x.denominator)

near, far = [], []
for m1 in range(-40, 41):
    for m2 in range(-40, 41):
        X = 2*m1
        Y = -4*X + 16*m2
        N = (49*max(abs(X)-1, 0)**2
             + max(abs(Y)-12, 0)**2)
        L = F(98696*N, 10000*196)
        if L < 200:
            near.append((m1, m2))
        elif L < 2500:
            far.append(L)

far_upper = sum(ceilfrac(scale/(L-120)) for L in far)
far_upper += ceilfrac(scale*F(7, 2)/F(8, 125)**2/(2500-120))
assert len(near) == 81
assert len(far) == 692
assert far_upper == 138690466
near = np.array(near, dtype=np.int64)

@njit
def bound_at(elo, ehi, lo, hi, units, scale, far_upper):
    v = far_upper
    for k in range(len(lo)):
        d = lo[k] - ehi
        if hi[k] < elo:
            v -= (95*units*scale)//(-100*d)
        elif d > 0:
            v += (units*scale+d-1)//d
        else:
            return 10**15
    return v

@njit
def certify(g, units, near, scale, far_upper):
    maxe = 120*units
    diff = np.zeros(maxe+1, np.int64)
    den = 10000*196*g*g
    for i in range(g//2):
        for j in range(g):
            lo = np.empty(len(near), np.int64)
            hi = np.empty(len(near), np.int64)
            for k in range(len(near)):
                X = 2*g*near[k, 0]+2*i+1-g
                Y = -4*X+8*(2*g*near[k, 1]+2*j+1-g)
                a = max(abs(X)-1, 0)
                b = max(abs(Y)-12, 0)
                A = abs(X)+1
                B = abs(Y)+12
                lo[k] = 98696*units*(49*a*a+b*b)//den
                hi[k] = (98697*units*(49*A*A+B*B)+den-1)//den
            idx = np.argsort(lo)
            end = hi[idx[0]]
            for z in range(1, len(idx)+1):
                nxt = lo[idx[z]] if z < len(idx) else maxe+1
                if nxt > end:
                    start = end+1
                    last = min(nxt-1, maxe)
                    if last > start and start < maxe:
                        if bound_at(start, start+1, lo, hi, units, scale, far_upper) < 0:
                            a = start+1
                            b = last+1
                            while b-a > 1:
                                mid = (a+b)//2
                                if bound_at(start, mid, lo, hi, units, scale, far_upper) < 0:
                                    a = mid
                                else:
                                    b = mid
                            diff[start] += 2
                            diff[a] -= 2
                if z == len(idx) or nxt > maxe:
                    break
                end = max(end, hi[idx[z]])
    return np.cumsum(diff)[:-1]

counts = certify(g, units, near, scale, far_upper)
for k in range(3, 120*units+1):
    assert 12*40000*units*int(counts[k-1]) > g*g*343*k, k
kmin = min(range(3, 120*units+1), key=lambda k: F(int(counts[k-1]), k))
print('All energy intervals certified.')
print('Worst relative margin at:', F(kmin, units))
print('Number of certified boxes:', counts[kmin-1])
for E in [1, 40, 60, 80, 97, 98, 110, 120]:
    print(E, counts[E*units-1])
