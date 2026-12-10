"""Outward-rounded elementary certificate for B'(t) <= t/2 + 3/5, t>=1728.

No Bessel function or numerical quadrature routine is used.

F(s) = integral_0^3 exp(-2*s*v - (42/125)*v**3)
                    / sqrt((1011/1000)*v + 1/1152) dv,
U(s) = 2*sqrt(pi)/F(s).

The script verifies integral_{-infinity}^1 U < 7/2 and U(13/12) < 13/4.
For s<=-3, restricting F to 1<=v<=2 gives
    F(s) > 180*exp(-2*(s+3)),
since exp(28/5)>270 (its Taylor polynomial of degree 14 already exceeds
270) and sqrt((1011/1000)*v+1/1152)<3/2 there.  Thus U(s)<exp(2*(s+3))/50,
and its integral over (-infinity,-3) is <1/100.

U increases. On [-3,1] use 800 right endpoint rectangles of width 1/200.
On each v-cell of width 1/400, the cubic exponent is concave, hence its
minimum is an endpoint value. Integrate the reciprocal square root exactly
and bound the exponential by its endpoint minimum. All Decimal operations
that need rounding are widened in the required direction with next_minus
or next_plus. Decimal.exp and Decimal.sqrt are correctly rounded. pi<22/7
is used, so the script needs no numerical value of pi.
"""

from decimal import Decimal as D, getcontext
from fractions import Fraction
from time import monotonic

getcontext().prec = 40


def down(x):
    return x.next_minus()


def up(x):
    return x.next_plus()


def run():
    start = monotonic()
    # Exact rational check used for the analytically bounded s<-3 tail.
    term = Fraction(1)
    exp_lower = term
    for n in range(1, 15):
        term *= Fraction(28, 5*n)
        exp_lower += term
    assert exp_lower > 270

    v = [D(i)/400 for i in range(1201)]  # All these divisions terminate.
    beta = D('1.011')
    eps_lo, eps_hi = down(D(1)/1152), up(D(1)/1152)
    roots_lo = [down(down(beta*x+eps_lo).sqrt()) for x in v]
    roots_hi = [up(up(beta*x+eps_hi).sqrt()) for x in v]
    # Cell weight: (2000/1011)*(sqrt(beta*b+eps)-sqrt(beta*a+eps)).
    weights_lo = [
        down(down(down(roots_lo[i+1]-roots_hi[i])*2000)/1011)
        for i in range(1200)
    ]
    assert min(weights_lo) > 0
    numerator_hi = up(2*up(up(D(22)/7).sqrt()))

    def U_upper(s_hi):
        exponent_lo = []
        linear_coefficient_lo = down(-2*s_hi)
        for x in v:
            linear_lo = down(linear_coefficient_lo*x)
            cubic_hi = up(up(up(D('.336')*x)*x)*x)
            exponent_lo.append(down(linear_lo-cubic_hi))
        F_lo = D(0)
        for i in range(1200):
            exp_lo = down(min(exponent_lo[i], exponent_lo[i+1]).exp())
            F_lo = down(F_lo + down(weights_lo[i]*exp_lo))
        assert F_lo > 0
        return up(numerator_hi/F_lo)

    total_hi = D(0)
    for j in range(-599, 201):
        total_hi = up(total_hi+U_upper(D(j)/200))
    integral_hi = up(up(total_hi/200)+D('.01'))
    endpoint_hi = U_upper(up(D(13)/12))
    assert integral_hi < D('3.5')
    assert endpoint_hi < D('3.25')
    print('Integral upper enclosure:', integral_hi)
    print('U(13/12) upper enclosure:', endpoint_hi)
    print('Verified both strict inequalities; seconds:', monotonic()-start)


if __name__ == '__main__':
    run()
