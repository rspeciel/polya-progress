#!/usr/bin/env python3
"""Independent exact finite checks for the roadmap deductions.

Standard-library arithmetic only. These checks verify identities and stated
finite constants; they are not a spectral computation or a Pólya certificate.
Run with assertions enabled. JSON is printed to stdout; no file is modified.
"""
from fractions import Fraction as F
import json


def gadd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def gmul(a, b):
    return (a[0] * b[0] - a[1] * b[1],
            a[0] * b[1] + a[1] * b[0])


def clean(p):
    return {n: c for n, c in p.items() if c != (0, 0)}


def add(*polynomials):
    out = {}
    for p in polynomials:
        for n, c in p.items():
            out[n] = gadd(out.get(n, (F(0), F(0))), c)
    return clean(out)


def scale(p, r):
    return clean({n: (r * c[0], r * c[1]) for n, c in p.items()})


def mul(p, q):
    out = {}
    for n, c in p.items():
        for m, d in q.items():
            out[n + m] = gadd(out.get(n + m, (F(0), F(0))), gmul(c, d))
    return clean(out)


def derivative(p):
    # d/dphi exp(i n phi) = i n exp(i n phi).
    return clean({n: (-n * c[1], n * c[0]) for n, c in p.items()})


one = {0: (F(1), F(0))}
cosine = {-1: (F(1, 2), F(0)), 1: (F(1, 2), F(0))}
sine = {-1: (F(0), F(1, 2)), 1: (F(0), F(-1, 2))}
f = mul(add(one, scale(cosine, -1)),
        add(scale(one, 2), scale(cosine, F(3, 4)),
            scale(sine, F(-3, 4))))
fourier_f = add(scale(one, F(13, 8)), scale(cosine, F(-5, 4)),
                scale(mul(cosine, cosine), F(-3, 4)),
                scale(one, F(3, 8)), scale(sine, F(-3, 4)),
                scale(mul(sine, cosine), F(3, 4)))
assert f == fourier_f
assert add(one, scale(derivative(f), -1)) == scale(
    mul(add(one, scale(sine, -2)),
        add(one, scale(cosine, 3), scale(sine, -3))), F(1, 4))
assert f[0] == (F(13, 8), F(0))
assert sum((c[0] for c in f.values()), F(0)) == 0
assert sum((c[1] for c in f.values()), F(0)) == 0

# At the two interior minima, the positive lower bounds reduce to these
# rational squared comparisons. Signs before squaring are positive.
assert 11**2 * 17 > 45**2
assert 19**2 > 3**2 * 17
# pi < 22/7 < 13/4 implies mean(h)=13/(16 pi)>1/4.
assert F(22, 7) < F(13, 4)
# Nonnegative bracket: 2-(3/4)*sqrt(2)>0.
assert F(4) > F(9, 16) * 2

# Scalar spectral compression counterexample, after multiplication by pi:
# W= [[0,1],[1,0]], P=diag(1,0).
actual_compressed_h = F(5, 8)
polynomial_of_compression = F(13, 16)
assert polynomial_of_compression - actual_compressed_h == F(3, 16)

# Bessel J1: J1(t)/(t/2) >= 1-s/2+s^2/12-s^3/144,
# s=t^2/4 <= 81/25. Derivative is strictly negative everywhere.
s = F(81, 25)
j1_lower = 1 - s / 2 + s * s / 12 - s**3 / 144
assert j1_lower > 0
assert F(1, 6)**2 - 4 * F(1, 48) * F(1, 2) < 0
# Bessel J0(5/2): upper alternating truncation through n=4.
s0 = F(25, 16)
j0_upper = 1 - s0 + s0**2 / 4 - s0**3 / 36 + s0**4 / 576
assert j0_upper < 0
assert F(25, 2) < F(324, 25)

# Polynomial identities in d, represented by coefficient lists.
def pmul(p, q):
    out = [F(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] += a * b
    return out


grid_margin = pmul([F(1), F(-1, 2)], pmul([F(1), F(-1, 4)],
                                                       [F(1), F(-1, 4)]))
grid_margin[0] -= 1
grid_margin[1] += 1
assert grid_margin == [0, 0, F(5, 16), F(-1, 32)]
# Thus (1-d/2)(1-d/4)^2-(1-d)=d^2(10-d)/32>0 on 0<d<1/2.

out = {
    "status": "PASS",
    "arithmetic": "exact rational Laurent-polynomial and scalar arithmetic",
    "scattering": {
        "f_derivative_factorization": True,
        "f_mean": "13/8",
        "h_mean": "13/(16*pi)>1/4",
        "critical_point_signs": True,
        "compression_error_times_pi": str(F(3, 16)),
    },
    "mobius": {
        "J1_lower_polynomial_at_81_over_25": str(j1_lower),
        "J0_upper_at_5_over_2": str(j0_upper),
        "two_disk_comparison": "2*j01^2 < 25/2 < 324/25 < j11^2",
    },
    "localization": {
        "retained_margin_polynomial": "d^2*(10-d)/32",
    },
    "limits": [
        "No special-function interval computation was run.",
        "The trigonometric minorant also requires the written critical-point argument.",
        "No physical spectrum, general geometric closure, or full Pólya theorem is certified.",
    ],
}
print(json.dumps(out, indent=2))
