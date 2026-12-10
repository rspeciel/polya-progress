"""Exact lower certificate for a spurious capped mode in a side-eight disk."""
from fractions import Fraction as F
from itertools import product
from math import factorial

Q = 1 << 32
AREA = F(9, 50)
CAP = F(12, 5)
THRESHOLD = F(14001, 10000)
LABELS = list(product(range(-2, 2), repeat=2))


def floor(x):
    return x.numerator // x.denominator


def ceil(x):
    return -floor(-x)


def atan_interval(d):
    # Paired partial sums bound arctan(1/d) by the alternating series.
    low = sum(F((-1)**k, (2*k+1)*d**(2*k+1)) for k in range(16))
    return low, low + F(1, 33*d**33)


def pi_interval():
    a, b = atan_interval(5)
    c, d = atan_interval(239)
    # Machin's identity: pi = 16 atan(1/5) - 4 atan(1/239).
    lower, upper = F(3141592653589793, 10**15), F(3141592653589794, 10**15)
    assert lower < 16*a - 4*d <= 16*b - 4*c < upper
    return lower, upper


PI_LO, PI_HI = pi_interval()


def disk_moment(m):
    # a * 2 J1(2*sqrt(z))/(2*sqrt(z)), z = pi*a*m.
    z0, z1 = PI_LO * AREA * m, PI_HI * AREA * m
    assert z1 < 11
    lo = hi = F(0)
    for k in range(26):
        den = factorial(k) * factorial(k + 1)
        if k % 2:
            lo -= z1**k / den
            hi -= z0**k / den
        else:
            lo += z0**k / den
            hi += z1**k / den
    # The odd partial sum ends at 25. The next, positive term bounds the tail.
    hi += z1**26 / (factorial(26) * factorial(27))
    return floor(Q * AREA * lo), ceil(Q * AREA * hi)


dist = [[sum((a-b)**2 for a, b in zip(j, k)) for k in LABELS] for j in LABELS]
moment = {m: disk_moment(m) for row in dist for m in row}
mid = [[sum(moment[m]) // 2 for m in row] for row in dist]


def certify_box(i, j, depth):
    den = 2 << depth
    # Dimensionless twists in [i/den,(i+1)/den] x [j/den,(j+1)/den].
    weights = []
    for k, l in LABELS:
        x = max(abs(den*k+i), abs(den*k+i+1))
        y = max(abs(den*l+j), abs(den*l+j+1))
        weight = CAP - PI_HI**2 * (x*x+y*y) / (16*den*den)
        weights.append(max(0, floor(Q * weight)))
    # b is just a choice of trial coefficients; its rounding is unrestricted.
    b = [(sum(x*y for x, y in zip(row, weights)) // Q) for row in mid]
    y = [w*s for w, s in zip(weights, b)]
    norm_scaled = sum(w*s*s for w, s in zip(weights, b))
    if not norm_scaled:
        return False
    lower = 0
    for k in range(len(LABELS)):
        for l in range(k+1):
            c = y[k] * y[l] * (1 if l == k else 2)
            lo, hi = moment[dist[k][l]]
            lower += c * (lo if c >= 0 else hi)
    return THRESHOLD.denominator*lower > THRESHOLD.numerator*Q*Q*norm_scaled


def main():
    # Reflections of the centered disk reduce Haar twists to this quadrant.
    pending = [(0, 0, 0)]
    leaves = 0
    max_depth = 0
    while pending:
        i, j, depth = pending.pop()
        if certify_box(i, j, depth):
            leaves += 1
            max_depth = max(max_depth, depth)
        else:
            if depth == 11:
                raise ArithmeticError(f"unresolved twist box {(i,j,depth)}")
            pending.extend((2*i+di, 2*j+dj, depth+1)
                           for di, dj in product(range(2), repeat=2))
    assert 4*PI_LO > F(10032, 10000)*64*AREA
    assert PI_LO**3/(128*AREA) > F(9999, 10000)
    print(f"area fraction {AREA}, cap {CAP}, eigenvalue threshold {THRESHOLD}")
    print(f"complete closed twist cover: {leaves} leaves, maximum depth {max_depth}")
    print("capped count >= 1 for every twist; hard count = 0 for every twist")


if __name__ == "__main__":
    main()
