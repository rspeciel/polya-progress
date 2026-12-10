"""Rational enclosures at radius two for the exterior Green corrections."""

from fractions import Fraction as F
from math import factorial


class Interval:
    def __init__(self, lo, hi=None):
        self.lo = F(lo)
        self.hi = self.lo if hi is None else F(hi)
        assert self.lo <= self.hi

    def __add__(self, other):
        other = interval(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-interval(other))

    def __rsub__(self, other):
        return interval(other) + (-self)

    def __mul__(self, other):
        other = interval(other)
        ends = [a * b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(min(ends), max(ends))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = interval(other)
        assert other.lo * other.hi > 0
        return self * Interval(1 / other.hi, 1 / other.lo)

    def inside(self, low, high):
        return F(low) < self.lo <= self.hi < F(high)


def interval(x):
    return x if isinstance(x, Interval) else Interval(x)


def harmonic(n):
    return sum(F(1, i) for i in range(1, n + 1))


# The tail in 2 atanh(1/3) is at most its first numerator divided
# by the first denominator, times the geometric factor 9/8.
logtwo_start = 2 * sum(F(1, (2*j+1) * 3**(2*j+1)) for j in range(12))
logtwo = Interval(logtwo_start, logtwo_start + F(9, 4*25*3**25))
# The harmonic-sum error H_N - log N - gamma is between
# 1/(2(N+1)) and 1/(2N). This follows by summing the bounds
# 1/[2(k+1)(k+2)] < log(1+1/k)-1/(k+1) < 1/[2k(k+1)].
n = 2048
gamma = harmonic(n) - 11*logtwo - Interval(F(1, 2*(n+1)), F(1, 2*n))
a = [F(1, factorial(j)**2) for j in range(11)]
# In all six sums below the omitted absolute coefficients are at most
# j^2/(j!)^2, j>=11. Their tail is less than 10^-13 by a geometric bound.
assert F(11**2, factorial(11)**2) / (1-F(1, 11**2)) < F(1, 10**13)
tail = Interval(-F(1, 10**13), F(1, 10**13))
i0 = sum(a) + tail
i1 = sum(v/(j+1) for j, v in enumerate(a)) + tail
j0 = sum((-1)**j*v for j, v in enumerate(a)) + tail
j1 = sum((-1)**j*v/(j+1) for j, v in enumerate(a)) + tail
k0 = sum(harmonic(j)*v for j, v in enumerate(a)) + tail - gamma*i0
k1 = i0/2 + gamma*i1 - (sum(j*harmonic(j)*v for j, v in enumerate(a)) + tail)
p, q = i1/i0, k1/k0
assert (j1/j0).inside("2.575", "2.577")

b, h = [q], [Interval(0)]
enclosures = [("1.917", "1.920"), ("2.460", "2.464"), ("2.922", "2.928")]
for j, bounds in enumerate(enclosures, start=1):
    derivative = sum(b[u]*b[v] for u in range(j) for v in range(j-u)) - j
    b.append(derivative/j)
    h.append((b[j] - sum(b[u]*h[j-u] for u in range(1, j))) / (p+q))
    x = sum(h)
    assert x.hi < 1
    assert ((q+p*x)/(1-x)).inside(*bounds)

print("Verified the three Robin intervals and the critical impedance.")
