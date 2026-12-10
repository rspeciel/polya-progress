"""Exclude the two endpoint equations and an underpaid area for a radial well."""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial

SCALE = 10**22


class Interval:
    """Endpoints are integer multiples of 1/SCALE. All divisions round outward."""

    def __init__(self, low, high=None):
        if high is None:
            value = F(low) * SCALE
            self.low = value.numerator // value.denominator
            self.high = -(-value.numerator // value.denominator)
        else:
            self.low, self.high = low, high

    def __add__(self, other):
        other = bounds(other)
        return Interval(self.low + other.low, self.high + other.high)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.high, -self.low)

    def __sub__(self, other):
        return self + (-bounds(other))

    def __rsub__(self, other):
        return bounds(other) + (-self)

    def __mul__(self, other):
        other = bounds(other)
        products = [x*y for x in (self.low, self.high)
                    for y in (other.low, other.high)]
        return Interval(min(products) // SCALE, -(-max(products) // SCALE))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = bounds(other)
        assert other.low > 0
        reciprocal = Interval(SCALE**2 // other.high, -(-SCALE**2 // other.low))
        return self * reciprocal

    def __rtruediv__(self, other):
        return bounds(other) / self


def bounds(x):
    return x if isinstance(x, Interval) else Interval(x)


G = F(7200, 718301)
V = F(9, 799)
ALPHA = F(10027, 10000)
E = G * (1 + V/4) / (1 - G/4)
A = bounds(V/E)
K = 1 + A
BUDGET = bounds(E/(ALPHA*G))
TAIL = Interval(-100, 100)


@lru_cache(None)
def bessel(radius, core=False):
    """Return J, J', S, S' for the series in the accompanying proof."""
    x = bounds(radius)
    coefficient = bounds(1) if core else K
    z = -(x*x*coefficient/4)
    term = bounds(1)
    regular, derivative = term, bounds(0)
    harmonic_part, harmonic_derivative = bounds(0), bounds(0)
    harmonic_number = bounds(0)
    for j in range(1, 45):
        term = term * z / (j*j)
        harmonic_number += F(1, j)
        term_derivative = 2*j*term/x
        regular += term
        derivative += term_derivative
        harmonic_part -= harmonic_number*term
        harmonic_derivative -= harmonic_number*term_derivative
    return (regular + TAIL, derivative + TAIL,
            harmonic_part + TAIL, harmonic_derivative + TAIL)


@lru_cache(None)
def small_log(x):
    """For 1<=x<=2, use log(x)=2 atanh((x-1)/(x+1))."""
    z = bounds((x-1)/(x+1))
    z2 = z*z
    power, total = z, z
    for j in range(1, 30):
        power *= z2
        total += power/(2*j+1)
    return 2*total + TAIL


@lru_cache(None)
def log_value(x):
    exponent = 0
    while x < 1:
        x *= 2
        exponent -= 1
    while x >= 2:
        x /= 2
        exponent += 1
    return small_log(x) + exponent * small_log(F(2))


@lru_cache(None)
def core_ratio(c):
    regular, derivative, _, _ = bessel(c, core=True)
    return -derivative/regular


@lru_cache(None)
def outer_coefficients(c):
    ratio = core_ratio(c)
    regular, derivative, harmonic, harmonic_derivative = bessel(c)
    x = bounds(c)
    log_coeff = x*(-regular*K*ratio - derivative)
    regular_coeff = x*(regular/x + harmonic_derivative + K*ratio*harmonic)
    return log_coeff, regular_coeff


def endpoints(c, r):
    log_coeff, regular_coeff = outer_coefficients(c)
    regular, derivative, harmonic, harmonic_derivative = bessel(r)
    coefficient = regular_coeff + log_coeff*(log_value(r)-log_value(c))
    value = regular*coefficient + log_coeff*harmonic
    slope = derivative*coefficient + log_coeff*(regular/bounds(r)+harmonic_derivative)
    return value, slope


def paid_area(c, r):
    return (bounds(c*c) + A*bounds(r*r) - 2*bounds(c)*core_ratio(c))/(4*K)


def nonzero(value, error):
    return value.low > error.high or value.high < -error.high


def excluded(c0, c1, r0, r1):
    if r1 < c0 or paid_area(c1, r0).low > BUDGET.high:
        return True
    c = (c0+c1)/2
    r = max(c, (r0+r1)/2)
    width_c, width_r = bounds((c1-c0)/2), bounds(max(r-r0, r1-r))
    value, slope = endpoints(c, r)
    # J0 decreases. |J1|, |J1'|<=1 by the integral formula.
    jmin = bessel(c1, core=True)[0]
    mid_j1 = -bessel(c, core=True)[1]
    upper_ratios = [1/jmin, (mid_j1 + width_c)/jmin]
    ratio = min(upper_ratios, key=lambda upper: upper.high)
    sqrt_upper = bounds(F(3, 2))
    value_max = 1 + sqrt_upper*ratio
    slope_max = sqrt_upper + K*ratio
    dc_value_max = K*ratio + sqrt_upper*ratio*ratio
    dc_slope_max = sqrt_upper*K*ratio + K*ratio*ratio
    value_error = dc_value_max*width_c + slope_max*width_r
    slope_error = dc_slope_max*width_c + (K*value_max + slope_max/bounds(c0))*width_r
    return nonzero(value + A, value_error) or nonzero(slope, slope_error)


def check():
    a, budget = V/E, E/(ALPHA*G)
    assert F(1117, 1000) < a < F(1119, 1000)
    assert 1 < budget < F(1003, 1000)
    # c<=1/2 gives ratio<=4/15. c<=2.01 gives ratio<5.
    assert 1 + (1+a)*F(4, 15)**2 < a*a
    assert 4*budget < F(201, 100)**2
    assert bessel(F(201, 100), core=True)[0].low > SCALE//5
    assert 4*(1+a)*budget + 2*F(201, 100)*5 < 36*a
    # With |z|<=20, j>=45, every omitted harmonic/derivative term
    # is bounded by 4*j*j*20**j/(j!)**2. Successive ratios < 1/2.
    assert 8*45**2 * F(20**45, factorial(45)**2) < F(100, SCALE)
    assert 2*F(1, 3)**61/(61*(1-F(1, 9))) < F(100, SCALE)
    work = [(F(1, 2), F(201, 100), F(1, 2), F(6))]
    checked = 0
    while work:
        c0, c1, r0, r1 = work.pop()
        checked += 1
        if excluded(c0, c1, r0, r1):
            continue
        if min(c1-c0, r1-r0) < F(1, 10**7):
            raise ArithmeticError("unresolved endpoint box")
        if c1-c0 > r1-r0:
            mid = (c0+c1)/2
            work.extend([(c0, mid, r0, r1), (mid, c1, r0, r1)])
        else:
            mid = (r0+r1)/2
            work.extend([(c0, c1, r0, mid), (c0, c1, mid, r1)])
    print(f"Graph threshold {G}, continuum threshold {E}, potential ratio {a}")
    print(f"Allowed normalized continuum area {budget}")
    print(f"Excluded every feasible endpoint pair in {checked} boxes.")


if __name__ == "__main__":
    check()
