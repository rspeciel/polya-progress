#!/usr/bin/env python3
"""Exact certificates for tunable square-cell parameters in the 99% program.

This standalone standard-library checker verifies the four-by-four bulk
symbol certificate, a sharp mass-budget bound for a Neumann cell with an
arbitrary measurable missing set, and the combined theta/area/bulk budget.
It does not enumerate the full geometric family or certify its runtime.

All acceptance conditions use exact integers or outward rational intervals.
The reported decimal values and elapsed time are diagnostic only. The
acceptance tests remain enabled when Python is invoked with -O.
"""

from argparse import ArgumentParser
from fractions import Fraction as F
from math import comb, factorial, isqrt
from time import perf_counter
import json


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
    """Alternating-series enclosures for any rational 0 < a < 1."""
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


def coefficient_enclosures(a):
    """Enclose the six coefficients and all inertia/endpoint sign conditions."""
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
    grid = 10**6
    lower_endpoints = [
        F((value.lo.numerator * grid) // value.lo.denominator, grid)
        for value in coefficients
    ]
    for value, lower in zip(coefficients, lower_endpoints):
        require(value.hi < lower + F(1, grid),
                "coefficient interval crosses its displayed box")
    require(all(value > 0 for value in lower_endpoints[1:]),
            "nonconstant coefficient signs failed")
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


def bernstein_certificate(lower_endpoints, a, rho_bulk):
    """Check the 21 rational Bernstein coefficients on the whole t interval."""
    radius_squared_over_four = a * a * rho_bulk / 4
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
    require(min(bernstein) > 0, "Bernstein positivity margin failed")
    return bernstein



def lattice_shell_weights(radius_squared):
    """Multiplicity in Z^2 of every nonzero squared radius <= the cutoff."""
    weights = {}
    for i in range(isqrt(radius_squared) + 1):
        for j in range(isqrt(radius_squared - i * i) + 1):
            n = i * i + j * j
            if n:
                weight = (1 if i == 0 else 2) * (1 if j == 0 else 2)
                weights[n] = weights.get(n, 0) + weight
    return weights


def mass_budget_certificate(a, delta, c_max=F(99, 100)):
    """Greedy exact upper bound using all pointwise coefficient caps and Parseval.

    The scaled squared Fourier coefficients obey 0<=z_ij<=c_i*c_j and
    sum(z_ij)=delta^-1-1. The positive resolvent weights decrease with
    i^2+j^2, so the maximal weighted sum fills the lowest shells first.
    """
    require(0 < a < 1 and 0 < delta < 1, "invalid cell or missing-area input")
    require(0 < c_max < 1, "C maximum must lie strictly between zero and one")
    target = 1 / delta - 1
    radius_squared = 1
    while True:
        weights = lattice_shell_weights(radius_squared)
        if sum(weights.values()) >= target:
            break
        radius_squared *= 2
    pi = 16 * atan_bounds(F(1, 5), 85) - 4 * atan_bounds(F(1, 239), 24)
    total = Interval(0)
    consumed = F(0)
    shell_count = 0
    cutoff_shell = None
    final_mass = None
    for n in sorted(weights):
        mass = min(F(weights[n]), target - consumed)
        if mass <= 0:
            break
        denominator = pi * pi * n - a * a
        require(denominator.lo > 0, "nonconstant resolvent is not positive")
        total += a * a * mass / denominator
        consumed += mass
        shell_count += 1
        cutoff_shell, final_mass = n, mass
    require(consumed == target, "frequency mass was not fully assigned")
    require(total.hi < c_max, "Neumann missing-area certificate failed")
    # pi > 3 gives q(w) > beta*||w||^2 for the nonconstant part.
    beta = 9 / (a * a) - 1
    require(beta > 0, "Neumann spectral gap is not positive")
    lambda_lower = 1 + (1 - c_max) / (c_max + 1 / beta)
    require(lambda_lower > 1, "claimed local spectral gap is not positive")
    return {
        "C_upper_exact": str(total.hi),
        "C_upper_decimal": float(total.hi),
        "C_max": str(c_max),
        "lambda_lower_exact": str(lambda_lower),
        "lambda_lower_decimal": float(lambda_lower),
        "cutoff_shell": cutoff_shell,
        "occupied_frequency_shells": shell_count,
        "last_shell_mass": str(final_mass),
    }


def run_certificate(a, rho_bulk, delta, theta, c_max, reserve, bernstein_margin=F(0)):
    started = perf_counter()
    require(0 < a < 1, "this exported checker covers 0<a<1")
    require(rho_bulk >= 1 and a * a * rho_bulk < 9,
            "Taylor radius lies outside the proved range")
    require(0 < theta <= 1 and reserve >= 0, "invalid target parameters")
    coefficients = coefficient_enclosures(a)
    bernstein = bernstein_certificate(coefficients, a, rho_bulk)
    require(bernstein_margin >= 0 and min(bernstein) > bernstein_margin,
            "requested Bernstein margin failed")
    hole = mass_budget_certificate(a, delta, c_max)
    ratio = theta * rho_bulk / (1 - delta)
    require(ratio <= 1 - reserve, "combined bulk/area reserve is insufficient")
    return {
        "scope": "Exact local and full-rectangle certificates; not the universal enumeration",
        "a": str(a), "rho_bulk": str(rho_bulk), "delta": str(delta),
        "theta": str(theta), "required_reserve": str(reserve),
        "required_bernstein_margin": str(bernstein_margin),
        "coefficient_lower_bounds": [str(x) for x in coefficients],
        "coefficient_box_width": "1/1000000",
        "bernstein_degree": len(bernstein) - 1,
        "bernstein_minimum_exact": str(min(bernstein)),
        "bernstein_minimum_decimal": float(min(bernstein)),
        "neumann_hole": hole,
        "combined_ratio_exact": str(ratio),
        "remaining_margin_ppm": float((1 - ratio) * 1_000_000),
        "acceptance_arithmetic": "integer and outward dyadic Fraction intervals",
        "elapsed_seconds": perf_counter() - started,
    }, bernstein


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--a", type=F, default=F(51, 80))
    parser.add_argument("--rho", type=F, default=F(12501, 12500))
    parser.add_argument("--delta", type=F, default=F(3, 8000))
    parser.add_argument("--theta", type=F, default=F(49977, 50000))
    parser.add_argument("--c-max", type=F, default=F(99, 100))
    parser.add_argument("--reserve", type=F, default=F(1, 200000))
    parser.add_argument("--bernstein-margin", type=F, default=F(1, 100000))
    parser.add_argument("--show-bernstein", action="store_true")
    args = parser.parse_args()
    result, bernstein = run_certificate(
        args.a, args.rho, args.delta, args.theta, args.c_max, args.reserve,
        args.bernstein_margin)
    if args.show_bernstein:
        result["bernstein_coefficients_exact"] = [str(x) for x in bernstein]
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
