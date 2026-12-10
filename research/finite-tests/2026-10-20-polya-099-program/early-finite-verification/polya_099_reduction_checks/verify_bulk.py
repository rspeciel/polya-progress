#!/usr/bin/env python3
"""Exact rational checks for the spectral reductions in spectral.tex.

This is a small certificate checker, not the universal 99%-Polya program.
It verifies the six coefficient enclosures for the full-square Bloch
determinant, the degree-20 Bernstein positivity certificate, the improved
Neumann-hole constant, and the stated area-budget identity.

All acceptance decisions use integers and fractions.Fraction.  Interval
endpoints are rounded outwards to a fixed dyadic grid.  No floating-point
value is used to accept a mathematical assertion.  The elapsed time at the
end is a diagnostic only.  This program needs only the Python standard
library and keeps its checks active when Python is invoked with -O.

Run:
    python verify_bulk.py

Use --show-bernstein to print the 21 exact Bernstein coefficients as
fractions.  Their numerators and denominators are intentionally not rounded.
"""

from argparse import ArgumentParser
from fractions import Fraction as F
from math import comb, factorial
from time import perf_counter


DYADIC_BITS = 160
DYADIC_SCALE = 1 << DYADIC_BITS


def require(condition, message):
    """An assertion that is not disabled by python -O."""
    if not condition:
        raise ArithmeticError(message)


class Interval:
    """Closed rational interval, with outward dyadic rounding after each op."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        lo = F(lo)
        hi = lo if hi is None else F(hi)
        require(lo <= hi, "reversed interval endpoints")
        self.lo = F(
            (lo.numerator * DYADIC_SCALE) // lo.denominator,
            DYADIC_SCALE,
        )
        self.hi = F(
            -((-hi.numerator * DYADIC_SCALE) // hi.denominator),
            DYADIC_SCALE,
        )

    def __add__(self, other):
        other = as_interval(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-as_interval(other))

    def __rsub__(self, other):
        return as_interval(other) + (-self)

    def __mul__(self, other):
        other = as_interval(other)
        endpoints = (
            self.lo * other.lo,
            self.lo * other.hi,
            self.hi * other.lo,
            self.hi * other.hi,
        )
        return Interval(min(endpoints), max(endpoints))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = as_interval(other)
        require(other.lo * other.hi > 0, "division interval contains zero")
        return self * Interval(1 / other.hi, 1 / other.lo)

    def __rtruediv__(self, other):
        return as_interval(other) / self

    def __pow__(self, exponent):
        require(
            isinstance(exponent, int) and exponent >= 0,
            "interval exponent must be a nonnegative integer",
        )
        if exponent == 0:
            return Interval(1)
        if exponent % 2:
            return Interval(self.lo**exponent, self.hi**exponent)
        if self.lo >= 0:
            return Interval(self.lo**exponent, self.hi**exponent)
        if self.hi <= 0:
            return Interval(self.hi**exponent, self.lo**exponent)
        return Interval(0, max(self.lo**exponent, self.hi**exponent))


def as_interval(value):
    return value if isinstance(value, Interval) else Interval(value)


def atan_bounds(x, terms):
    """Alternating-series enclosure of atan(x), for rational 0 < x < 1."""
    x = F(x)
    require(0 < x < 1 and terms >= 1, "invalid arctangent input")
    partial = sum(
        ((-1) ** j) * x ** (2 * j + 1) / F(2 * j + 1)
        for j in range(terms)
    )
    omitted = ((-1) ** terms) * x ** (2 * terms + 1) / F(2 * terms + 1)
    return Interval(min(partial, partial + omitted), max(partial, partial + omitted))


def sqrt_bounds(value):
    """Rational bisection enclosure; only the fixed interval [0,16) is needed."""
    value = as_interval(value)
    require(0 <= value.lo <= value.hi < 16, "square-root input outside [0,16)")

    def floor_scaled_root(target):
        lower, upper = 0, 4 * DYADIC_SCALE
        while upper - lower > 1:
            middle = (lower + upper) // 2
            if F(middle * middle, DYADIC_SCALE * DYADIC_SCALE) <= target:
                lower = middle
            else:
                upper = middle
        return lower

    return Interval(
        F(floor_scaled_root(value.lo), DYADIC_SCALE),
        F(floor_scaled_root(value.hi) + 1, DYADIC_SCALE),
    )


def exp_bounds(value, terms=125):
    """Positive Taylor series with a geometric upper bound on its tail."""
    value = as_interval(value)
    require(0 < value.lo <= value.hi < 4, "exponential input outside (0,4)")
    require(terms + 2 > 4, "too few exponential terms")
    total = Interval(1)
    term = Interval(1)
    for j in range(1, terms + 1):
        term = term * value / j
        total += term
    # For 0 < x < 4, each ratio after the first omitted term is at most
    # 4/(terms+2), and the first omitted term is at most 4^(N+1)/(N+1)!.
    tail = F(4 ** (terms + 1), factorial(terms + 1)) / (1 - F(4, terms + 2))
    return total + Interval(0, tail)


def sin_cos_bounds(value, terms=50):
    """Alternating-series enclosures, here used only at a = 3/8."""
    value = F(value)
    require(0 < value < 1 and terms >= 1, "invalid sine/cosine input")
    sine = sum(
        ((-1) ** j) * value ** (2 * j + 1) / factorial(2 * j + 1)
        for j in range(terms)
    )
    sine_omitted = (
        ((-1) ** terms) * value ** (2 * terms + 1) / factorial(2 * terms + 1)
    )
    cosine = sum(
        ((-1) ** j) * value ** (2 * j) / factorial(2 * j)
        for j in range(terms)
    )
    cosine_omitted = (
        ((-1) ** terms) * value ** (2 * terms) / factorial(2 * terms)
    )
    return (
        Interval(min(sine, sine + sine_omitted), max(sine, sine + sine_omitted)),
        Interval(
            min(cosine, cosine + cosine_omitted),
            max(cosine, cosine + cosine_omitted),
        ),
    )


def coefficient_enclosures():
    """Enclose the six coefficients and all inertia/endpoint sign conditions."""
    a = F(3, 8)
    sine, cosine = sin_cos_bounds(a)
    # Machin's identity: pi = 16 atan(1/5) - 4 atan(1/239).
    pi = 16 * atan_bounds(F(1, 5), 85) - 4 * atan_bounds(F(1, 239), 24)
    require(3 < pi.lo <= pi.hi < F(22, 7), "pi enclosure is invalid")

    u = -cosine / (a * sine)
    v = -1 / (a * sine)
    w = -1 / (a * a)
    z = sqrt_bounds(pi * pi - a * a)
    exponential = exp_bounds(z)
    u1 = (exponential * exponential + 1) / (
        z * (exponential * exponential - 1)
    )
    v1 = 2 * exponential / (z * (exponential * exponential - 1))
    k_squared = Interval(8) / (pi * pi - a * a) ** 2
    ell = 4 / (2 * pi * pi - a * a)

    alpha = 1 / (u + v + 2 * w)
    beta = 1 / (u + v - 2 * w)
    delta = (u - v) * (u1 + v1) - k_squared
    p = (u1 + v1) / delta
    q_squared = k_squared / (delta * delta)
    r = (u - v) / delta
    f = u1 - v1
    s = f / (f * f - ell * ell)
    t = -ell / (f * f - ell * ell)
    A = alpha + beta
    B = alpha - beta

    require(alpha.hi < 0 < beta.lo, "mean-sector inertia failed")
    require(delta.lo > 0 and (u - v).lo > 0, "mixed-sector positivity failed")
    require(f.lo > ell.hi > 0, "cosine-sector positivity failed")
    require(A.lo > 0 and p.lo > 0 and r.lo > 0, "positive endpoint pivots failed")
    require((p * r - q_squared).lo > 0, "positive mixed Schur pivot failed")
    require(s.lo > max(abs(t.lo), abs(t.hi)), "positive cosine Schur pivot failed")

    coefficients = [
        r * r * (A * A - B * B),
        r * s * (A * A - B * B) + 2 * A * p * r * r - 2 * A * q_squared * r,
        2 * A * s * (p * r - q_squared),
        (s * s - t * t) * (A * A - B * B)
        + 4 * A * p * r * s
        + 4 * p * p * r * r
        - 8 * p * q_squared * r
        - 4 * B * q_squared * t
        + 4 * q_squared * q_squared,
        2 * A * p * (s * s - t * t) + 4 * p * s * (p * r - q_squared),
        4 * p * p * (s * s - t * t),
    ]
    lower_endpoints = [
        F(numerator, 1_000_000)
        for numerator in (
            -25_229_612,
            670_377_530,
            847_418_722,
            2_599_256_440,
            2_087_686_340,
            1_284_555_178,
        )
    ]
    for index, (enclosure, lower) in enumerate(zip(coefficients, lower_endpoints)):
        require(enclosure.lo >= lower, f"coefficient c{index} is below its box")
        require(
            enclosure.hi < lower + F(1, 1_000_000),
            f"coefficient c{index} is above its box",
        )
    require(all(value > 0 for value in lower_endpoints[1:]), "nonconstant signs failed")
    return lower_endpoints


# Polynomials below are lists of exact power-basis coefficients, low degree first.
def polynomial_add(left, right):
    result = [F(0)] * max(len(left), len(right))
    for index, value in enumerate(left):
        result[index] += value
    for index, value in enumerate(right):
        result[index] += value
    return result


def polynomial_scale(polynomial, multiplier):
    return [value * multiplier for value in polynomial]


def polynomial_multiply(left, right):
    result = [F(0)] * (len(left) + len(right) - 1)
    for i, value_left in enumerate(left):
        for j, value_right in enumerate(right):
            result[i + j] += value_left * value_right
    return result


def polynomial_power(polynomial, exponent):
    result = [F(1)]
    for _ in range(exponent):
        result = polynomial_multiply(result, polynomial)
    return result


def polynomial_compose(outer, inner):
    result = [F(0)]
    for exponent, coefficient in enumerate(outer):
        result = polynomial_add(
            result, polynomial_scale(polynomial_power(inner, exponent), coefficient)
        )
    return result


def bernstein_certificate(lower_endpoints):
    """Check the 21 rational Bernstein coefficients on the whole t interval."""
    radius_squared_over_four = F(9, 256) * F(125003, 125000)
    tangent_square_lower = [
        F(0), F(1), F(2, 3), F(17, 45), F(62, 315), F(1382, 14175)
    ]
    S = radius_squared_over_four
    X = polynomial_compose(tangent_square_lower, [F(0), S / 2])
    Y = polynomial_compose(tangent_square_lower, [S, -S / 2])
    XY = polynomial_multiply(X, Y)
    X_plus_Y = polynomial_add(X, Y)
    nonconstant_terms = [
        X_plus_Y,
        polynomial_add(polynomial_multiply(X, X), polynomial_multiply(Y, Y)),
        XY,
        polynomial_multiply(XY, X_plus_Y),
        polynomial_multiply(XY, XY),
    ]
    polynomial = [lower_endpoints[0]]
    for coefficient, monomial in zip(lower_endpoints[1:], nonconstant_terms):
        polynomial = polynomial_add(polynomial, polynomial_scale(monomial, coefficient))
    degree = len(polynomial) - 1
    require(degree == 20 and polynomial[-1] != 0, "unexpected Bernstein degree")
    bernstein = [
        sum(polynomial[k] * F(comb(i, k), comb(degree, k)) for k in range(i + 1))
        for i in range(degree + 1)
    ]
    require(len(bernstein) == 21, "unexpected Bernstein coefficient count")
    require(min(bernstein) > F(1, 100_000), "Bernstein positivity margin failed")
    return bernstein


def hole_and_budget_certificate():
    """Small exact harmonic-sum certificate and the compatible area budget."""
    K = 2048
    harmonic = sum(F(1, j) for j in range(1, K + 1))
    harmonic_squared = sum(F(1, j * j) for j in range(1, K + 1))
    C_upper = (F(44, 7) * harmonic + 2 * harmonic_squared) / 63 + F(
        14_062_499, 64 * (K + 1) ** 2 - 1
    )
    require(C_upper < F(231, 250), "uniform Neumann-hole certificate failed")
    shifted_gap = (1 - F(231, 250)) / (F(231, 250) + F(1, 63))
    require(shifted_gap == F(1197, 14803), "quantitative shifted gap is incorrect")
    require(1 + shifted_gap == F(16000, 14803), "Neumann-hole eigenvalue gap is incorrect")
    theta = F(29999, 30000)
    rho_bulk = F(125003, 125000)
    delta_new = F(1, 14_062_500)
    ratio = theta * rho_bulk / (1 - delta_new)
    require(ratio == F(11_249_894_991, 11_249_999_200), "new area-budget identity failed")
    require(1 - ratio == F(104_209, 11_249_999_200), "new area-budget margin failed")
    require(ratio < 1, "new area budget is insufficient")
    old_ratio = theta * rho_bulk / (1 - F(1, 100_000))
    require(
        old_ratio - 1 == F(2497, 3_749_962_500),
        "old area-budget comparison is incorrect",
    )


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--show-bernstein", action="store_true", help="print all exact Bernstein fractions"
    )
    args = parser.parse_args()
    started = perf_counter()
    lower_endpoints = coefficient_enclosures()
    for index, lower in enumerate(lower_endpoints):
        print(f"c{index} in [{lower}, {lower + F(1, 1_000_000)})")
    bernstein = bernstein_certificate(lower_endpoints)
    print("PASS: local inertia and Brillouin-edge positivity conditions.")
    print("PASS: all 21 degree-20 Bernstein coefficients are strictly > 1/100000.")
    if args.show_bernstein:
        for index, coefficient in enumerate(bernstein):
            print(f"Bernstein[{index}] = {coefficient}")
    hole_and_budget_certificate()
    print("PASS: Neumann-hole C < 231/250 and eigenvalue > 16000/14803.")
    print("PASS: theta*rho_bulk/(1-delta_new) = 11249894991/11249999200 < 1.")
    print("Scope: local and rectangular bulk certificates; not a universal 99% proof.")
    print(f"Elapsed diagnostic time: {perf_counter() - started:.6f} s")


if __name__ == "__main__":
    main()
