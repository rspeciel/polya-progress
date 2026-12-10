"""Rational lower bounds for the disk-maximum transform and shape 19/7."""

from fractions import Fraction as Q
from math import factorial


def poly(x, n):
    return sum((-x) ** j / factorial(j) for j in range(n + 1))


def exp_bounds(x):
    """Taylor remainders after reduction to x/32. Round safe sides."""
    scale = 10**10
    lower = max(0, poly(x / 32, 9)) ** 32
    upper = poly(x / 32, 10) ** 32
    return Q((lower * scale).__floor__(), scale), Q((upper * scale).__ceil__(), scale)


def bessel(j, lo, hi, n):
    """Endpoint term bounds in J_j on [lo,hi], j=0,1, including truncation."""
    def term(z, i):
        return (z / 2) ** (2*i+j) / (factorial(i) * factorial(i+j))
    lower = sum((-1)**i * term(lo if i % 2 == 0 else hi, i) for i in range(n+2))
    upper = sum((-1)**i * term(hi if i % 2 == 0 else lo, i) for i in range(n+1))
    return lower, upper  # n even


def disk():
    lo, hi = Q(2404, 1000), Q(2405, 1000)
    assert bessel(0, lo, lo, 8)[0] > 0 > bessel(0, hi, hi, 8)[1]
    jlo, jhi = bessel(1, lo, hi, 8)
    assert 2/(hi*jhi) > Q(159, 100)
    assert 2/(lo*jlo) < Q(161, 100)
    assert hi**2/4 < Q(1447, 1000)
    assert (Q(54, 10)-lo)**2 * (1+1/(4*lo**2)) < Q(31, 10)**2

    log2 = Q(69315, 100000)
    u = Q(1, 3)
    assert 2*(sum(u**(2*j+1)/(2*j+1) for j in range(5))
              + u**11/(11*(1-u**2))) < log2

    # A positive lower step approximation for the gain in the CDF over
    # (1-2 exp(-w))_+. The complete range outside these panels is dropped.
    m = 800
    moments = [Q(0) for _ in range(18)]
    for j in range(m//8, 2*m):
        l, r = Q(j, m), Q(j+1, m)
        low = Q(159, 100)*exp_bounds(Q(1447, 1000)/l)[0]
        low -= Q(161, 100)*exp_bounds(Q(729, 100)/r)[1]
        high = max(0, 1-2*exp_bounds(r)[0])
        gain = max(0, low-high)/m
        for i in range(len(moments)):
            moments[i] += gain * r**i

    def phi(q):
        extra = sum((-q)**j * moments[j] / factorial(j) for j in range(18))
        return poly(q*log2, 13)/(1+q) + q*extra

    h, T, C = Q(63, 100), Q(29, 10), Q(417, 200)
    def K(v):
        return phi((h-v)/(1-h))/(1-v)
    init = C * K(Q(0)) - 1/T
    panels = 64
    total = C*h/panels * sum(K(h*(2*j+1)/(2*panels)) for j in range(panels)) - 1
    assert init > 0 and total > 0, (float(init), float(total))
    print("Kernel initial and integral slacks exceed", Q(1, 10**5))
    assert min(init, total) > Q(1, 10**5)


def shape():
    V, C, b, a = Q(19,10), Q(417,200), Q(734,1000), Q(5,7)
    x = b*V
    exp_upper = poly(-x, 12) + x**13 / factorial(13) / (1-x/14)
    assert exp_upper < (1+V)**2/C
    cs = [(-b)**j/factorial(j) for j in range(13)]
    out = -sum(cs[j]*V**j/(j-a) for j in range(1,13))
    out -= sum(cs[j]*V**(j+1)/(j+1-a) for j in range(13))
    out += 1/a - C*sum((-1)**j*V**(-j-1)/(1+a+j) for j in range(13))
    assert out > Q(1, 250)
    print("Shape 19/7 normalized signed-integral lower bound:", out, "> 1/250")


if __name__ == "__main__":
    disk()
    shape()
