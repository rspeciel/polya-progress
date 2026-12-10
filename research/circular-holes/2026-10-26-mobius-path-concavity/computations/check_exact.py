#!/usr/bin/env python3
"""Exact arithmetic checks for the Möbius-path investigation.

Uses only the Python standard library. This checks geometric constants,
finite matrix examples and disk moments, not a PDE spectral certificate.
Run with assertions enabled. Prints JSON and writes no files.
"""
from fractions import Fraction as F
from math import isqrt
import json


class Q2:
    """The real quadratic field Q(sqrt(2))."""

    def __init__(self, a=0, b=0):
        self.a, self.b = F(a), F(b)

    @staticmethod
    def coerce(x):
        return x if isinstance(x, Q2) else Q2(x)

    def __add__(self, other):
        other = self.coerce(other)
        return Q2(self.a + other.a, self.b + other.b)

    __radd__ = __add__

    def __neg__(self):
        return Q2(-self.a, -self.b)

    def __sub__(self, other):
        return self + (-self.coerce(other))

    def __rsub__(self, other):
        return self.coerce(other) - self

    def __mul__(self, other):
        other = self.coerce(other)
        return Q2(self.a * other.a + 2 * self.b * other.b,
                  self.a * other.b + self.b * other.a)

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.coerce(other)
        denominator = other.a * other.a - 2 * other.b * other.b
        return self * Q2(other.a / denominator, -other.b / denominator)

    def __eq__(self, other):
        other = self.coerce(other)
        return self.a == other.a and self.b == other.b

    def interval(self):
        x, y = self.b * sqrt2_bounds[0], self.b * sqrt2_bounds[1]
        return self.a + min(x, y), self.a + max(x, y)


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def neg(x):
    return -x[1], -x[0]


def mul(x, y):
    p = [a * b for a in x for b in y]
    return min(p), max(p)


def scale(x, c):
    return mul(x, (F(c), F(c)))


def atan_bounds(q, n=40):
    terms = [(-1)**j * F(1, (2*j+1)*q**(2*j+1)) for j in range(n)]
    partial = sum(terms, F(0))
    following = partial + (-1)**n * F(1, (2*n+1)*q**(2*n+1))
    return min(partial, following), max(partial, following)


def decimal_enclosure(interval, places=12):
    """Outward-rounded decimal enclosure of exact rational endpoints."""
    multiplier = 10**places
    lo = interval[0].numerator * multiplier // interval[0].denominator
    hi = -((-interval[1].numerator * multiplier) // interval[1].denominator)

    def fmt(n):
        sign = '-' if n < 0 else ''
        n = abs(n)
        return f'{sign}{n // multiplier}.{n % multiplier:0{places}d}'

    return [fmt(lo), fmt(hi)]


assert __debug__, 'Run with assertions enabled.'
precision = 10**40
root_floor = isqrt(2 * precision**2)
assert root_floor**2 < 2 * precision**2 < (root_floor + 1)**2
sqrt2_bounds = F(root_floor, precision), F(root_floor + 1, precision)
# Machin's identity and alternating-series remainders give these bounds.
pi_bounds = add(scale(atan_bounds(5), 16), scale(atan_bounds(239), -4))
assert F(31, 10) < pi_bounds[0] < pi_bounds[1] < F(22, 7)

s = Q2(0, 1)
r, d, rho = s-1, 2-s, 3-2*s
assert r*r == rho
assert d-r == rho
assert d+r == 1
assert s*d == 2*r
assert s*d+rho == 1
assert d*d == 2*r*r

rho_i, rho2_i = rho.interval(), (rho*rho).interval()
central_area = mul(add((F(4), F(4)), neg(pi_bounds)), rho_i)
small_area = scale(add(central_area, neg(mul(pi_bounds, rho2_i))), F(1, 4))
inscribed_disk_area = mul(pi_bounds, rho2_i)
total_area = mul(pi_bounds, (1-4*rho-rho*rho).interval())
outer_pocket_area = add(scale(total_area, F(1, 4)), neg(small_area))
assert small_area[0] > 0
assert small_area[1] < inscribed_disk_area[0]
assert inscribed_disk_area[1] < outer_pocket_area[0]

# Convexification example: four permutations of a strictly admissible
# reciprocal spectrum, with the exact Weyl tail unchanged.
entries = [F(1, j+1) for j in range(1, 5)]
average = sum(entries) / 4
assert average == F(77, 240)
assert F(1, 4) < average < F(1, 3)
assert all(entries[j-1] < F(1, j) for j in range(1, 5))
for k in range(1, 5):
    assert k * average <= sum(entries[:k])

# B(z)=[[1,2z],[0,1]], |z|=1/10. Its squared singular values are
# (102 +/- 2 sqrt(101))/100. Prove both weak-Schatten candidates < 2.
assert 10**2 < 101 < 11**2
assert F(102+2*11, 100) < 2
assert F(2*(102-2*10), 100) < 2
assert 102 > 6*11  # the second candidate is the maximum on this circle
weak_norm_circle = (F(2*(102-2*11), 100), F(2*(102-2*10), 100))

moments = {}
for m in (0, 4):
    radial_second_moment = F(m+1, m+4)
    log_laplacian = 16 * (radial_second_moment - F(1, 2))
    moments[str(m)] = {
        'radial_second_moment': str(radial_second_moment),
        'log_laplacian': str(log_laplacian),
    }
assert moments['0']['log_laplacian'] == '-4'
assert moments['4']['log_laplacian'] == '2'

# Exact reciprocal-sum subharmonicity obstruction on two disjoint disks.
large_r2, small_r2, center_distance2 = F(1, 16), F(1, 64), F(1)
disk_area_fraction = large_r2 / (large_r2 + small_r2)
fraction_laplacian = (8 * disk_area_fraction * (1-disk_area_fraction)
    * (large_r2-small_r2)
    * (1-2*center_distance2/(large_r2+small_r2)))
assert disk_area_fraction == F(4, 5)
assert fraction_laplacian == F(-369, 250)

print(json.dumps({
    'status': 'all exact arithmetic assertions passed',
    'scope': 'geometry, finite matrix examples and disk moments only; no PDE spectrum computed',
    'five_hole_geometry': {
        'contact_identities': True,
        'r': decimal_enclosure(r.interval()),
        'd': decimal_enclosure(d.interval()),
        'rho': decimal_enclosure(rho_i),
        'inner_pocket_area': decimal_enclosure(small_area),
        'inscribed_disk_area': decimal_enclosure(inscribed_disk_area),
        'outer_pocket_area': decimal_enclosure(outer_pocket_area),
        'total_limit_area': decimal_enclosure(total_area),
        'strict_area_comparison': True,
    },
    'convexification': {
        'average_reciprocal': str(average),
        'first_violating_rank': 4,
        'rank_four_ratio': str(4*average),
    },
    'holomorphic_matrix': {
        'weak_schatten_squared_at_zero': 2,
        'weak_schatten_squared_on_radius_one_tenth': decimal_enclosure(weak_norm_circle),
    },
    'disk_output_moments': moments,
    'reciprocal_sum_obstruction': {
        'large_disk_area_fraction': str(disk_area_fraction),
        'laplacian_of_area_fraction': str(fraction_laplacian),
        'scope': 'exact two-disk coefficient; circular transfer is analytic, not a computed finite packing',
    },
}, indent=2))
