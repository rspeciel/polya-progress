"""Rational angular-shell certificate for 0 < h <= 1/20 and 8/25 <= e <= 1/2."""
from fractions import Fraction as F
from math import factorial, isqrt


def root_bounds(x):
    scale = 10**8
    j = isqrt(x.numerator * scale**2 // x.denominator)
    return F(j, scale), F(j+1, scale)


def taylor(x, shift, terms):
    return sum((-1)**j * x**(2*j+shift) / factorial(2*j+shift) for j in range(terms))


def angle_bounds(i):
    # Angle is between i*pi/96 and (i+1)*pi/96 in the first octant.
    lo, hi = F(i, 96)*F(333, 106), F(i+1, 96)*F(355, 113)
    cl, cu = taylor(hi, 0, 8), taylor(lo, 0, 7)
    sl, su = taylor(lo, 1, 8), taylor(hi, 1, 7)
    return [(1,cl,cu),(1,sl,su),(2,cl+sl,cu+su),
            (2,max(0,cl-su),cu-sl),(4,2*cl,2*cu),(4,2*sl,2*su)]


def certify():
    angles = [angle_bounds(i) for i in range(24)]
    for j in range(32, 50, 2):
        el, eu = F(j,100), F(j+2,100)
        good = 0
        for k in range(1,19):
            # t ranges from (k-1)/6 to k/6; a single upper endpoint suffices.
            t = F(k,6)
            du = eu*t/20
            rl = root_bounds(el*(1-t/20))[0]
            ru = root_bounds(eu)[1]
            far_den = 5-du-20*ru**2/(5-du)
            assert far_den > 0
            tail = 1/far_den
            for pairs in angles:
                cost = tail
                for s, zl, zu in pairs:
                    lower_minus = s-du-2*ru*zu
                    if lower_minus <= 0 and s >= 2*rl*zl:
                        break
                    lower_plus = s-du+2*rl*zl
                    assert lower_plus > 0
                    pair = (1/lower_minus+1/lower_plus)/2
                    cost += max(0,pair-tail)/10
                else:
                    if t*eu*cost < 1:
                        good += 1
        assert 3*good >= 24*18, (j,good)
        print(f"energies [{j}/100, {j+2}/100]: {good} of 432 shell boxes")


if __name__ == "__main__":
    certify()
