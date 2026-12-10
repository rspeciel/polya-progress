#!/usr/bin/env python3
"""Exact certificate for the joint-frame bound lambda_m > 71*pi*m/(25*A).

Default execution uses only Python's standard library and exact integers and
fractions.  --darboux adds an independent, exact upper Riemann sum.
--diagnostics checks finite matrices from exact separated rectangle spectra;
those floating-point checks are diagnostics, not proof inputs, and need numpy.
No files are written by this program.
"""
from __future__ import annotations

import argparse
from fractions import Fraction as Q
from math import isqrt, pi, sqrt

A_WEIGHT = Q(5, 6)
B_CUTOFF = Q(37, 12)
D_SLOPE = Q(55, 18)
TAU = Q(18, 55)
N_NUMERATOR = Q(47, 30)
H_BOUND = Q(4413, 2000)


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ArithmeticError(message)


def exact_certificate() -> Q:
    a, b, d = A_WEIGHT, B_CUTOFF, D_SLOPE
    require((1 + a**3) / d == Q(31, 60), "Trace constant mismatch")
    require(b - 1 - (1 + a**3) / d == N_NUMERATOR, "Dual numerator mismatch")

    # Compare the four coefficients of
    # a^3 + d(1-s) - a^3*s^3 - 3a(1-s) - (3a^2/2)(1-s^2)
    # and a^3(1-s)(s-2/5)^2.
    left = [a**3 + d - 3*a - Q(3, 2)*a*a,
            -d + 3*a, Q(3, 2)*a*a, -a**3]
    right = [a**3*Q(4, 25), -a**3*Q(24, 25),
             a**3*Q(9, 5), -a**3]
    require(left == right, "Cubic polynomial identity failed")

    # h is on its capped branch on [0,c], since the branch difference decreases.
    c = Q(9, 20)
    branch_margin = d*(b-c) - 3*(1+a*c)**3
    require(branch_margin == Q(3421, 13824), "Branch calculation mismatch")
    require(branch_margin > 0, "Incorrect capped branch")
    head = b*c-c*c/2-((1+a*c)**4-1)/(4*a*d)
    require(head == Q(1164117, 1126400), "Head integral mismatch")

    # The remaining unconstrained cubic integral is
    # (613/675)*sqrt(158) - (257/75)*sqrt(11)*atan(sqrt(158/99)).
    z_squared = a*(b-c)/(1+a*c)
    require(z_squared == Q(158, 99), "Tail substitution mismatch")
    prefactor_squared = Q(16, 27)*d*(1+a*b)**2/a**5
    require(prefactor_squared == Q(514, 225)**2*11,
            "Tail prefactor mismatch")
    require(Q(514, 675)*(1+1/(2*(1+z_squared))) == Q(613, 675),
            "Tail algebra mismatch")

    # Rational square-root enclosures.
    s_lo, s_hi = Q(12569805, 10**6), Q(12569806, 10**6)
    t_lo, t_hi = Q(3316624, 10**6), Q(3316625, 10**6)
    require(s_lo*s_lo < 158 < s_hi*s_hi, "sqrt(158) enclosure failed")
    require(t_lo*t_lo < 11 < t_hi*t_hi, "sqrt(11) enclosure failed")

    # Machin's identity and alternating arctangent series imply pi > pi_lo.
    pi_lo = Q(314159, 100000)
    machin_lo = 16*sum(((-1)**j)*Q(1, (2*j+1)*5**(2*j+1))
                       for j in range(4))-Q(4, 239)
    require(machin_lo > pi_lo, "Machin lower bound failed")

    # atan(z) = pi/4 + atan((z-1)/(z+1)); use four terms for the latter.
    z_lo = s_lo/(3*t_hi)
    u = (z_lo-1)/(z_lo+1)
    require(0 < u < 1, "Arctangent-series parameter out of range")
    atan_lo = pi_lo/4 + sum(((-1)**j)*u**(2*j+1)/(2*j+1)
                            for j in range(4))
    upper = head + Q(613, 675)*s_hi - Q(257, 75)*t_lo*atan_lo
    require(upper > 0, "Nonpositive integral upper bound")
    require(upper < H_BOUND, "Final integral inequality failed")
    require(N_NUMERATOR/H_BOUND > Q(71, 100), "Final coefficient failed")
    require(Q(470, 213)-H_BOUND == Q(31, 426000),
            "Final rational margin mismatch")

    print("PASS: cubic identity and analytic integral certificate")
    print("H < U < 4413/2000 < 470/213")
    print("U =", upper)
    print("Exact certified lower bound for t = A*lambda_m/(4*pi*m):")
    print(N_NUMERATOR/upper)
    print("Diagnostic decimal of that rational bound:", float(N_NUMERATOR/upper))
    print("Therefore lambda_m > (71*pi/25)*m/A.")
    return upper


def ceil_fraction(value: Q) -> int:
    return -((-value.numerator)//value.denominator)


def ceil_sqrt_fraction(value: Q) -> int:
    if value < 0:
        raise ValueError("A square-root upper bound needs a nonnegative value")
    root = isqrt(value.numerator//value.denominator)
    return root if root*root*value.denominator == value.numerator else root+1


def darboux_certificate() -> None:
    # h is nonincreasing: every function in its defining supremum is.
    # Thus a left-endpoint sum is an upper bound for its integral.
    count, scale = 1 << 16, 1 << 64
    a, b, d = A_WEIGHT, B_CUTOFF, D_SLOPE
    total = 0
    for i in range(count):
        x = b*i/count
        v, w = b-x, 1+a*x
        if d*v >= 3*w**3:
            total += ceil_fraction(scale*(v-w**3/d))
        else:
            total += ceil_sqrt_fraction(scale*scale*Q(4, 27)*d*(v/w)**3)
    require(total == 865128854657930704629186, "Darboux sum mismatch")
    upper = b*total/(count*scale)
    require(upper < H_BOUND, "Darboux bound insufficient")
    print("PASS: independent exact Darboux certificate")
    print("sum =", total)
    print("H <=", upper)


def rectangle_diagnostics() -> None:
    import numpy as np

    a, d = float(A_WEIGHT), float(D_SLOPE)
    print("Rectangle diagnostics (not proof inputs):")
    print("aspect  m       r          e          trace3/m   upper/m     t")
    cases = [(1., 1), (1., 8), (1., 32), (1., 128),
             (100., 8), (100., 32), (100., 128), (10000., 128)]
    for aspect, count in cases:
        length, width = sqrt(aspect), 1/sqrt(aspect)
        modes = sorted((pi*pi*(p*p/length**2+q*q/width**2), p, q)
                       for p in range(1, count+1)
                       for q in range(1, count+1))[:count]
        eig = np.array([row[0] for row in modes])
        cutoff = float(eig[-1])
        s = eig/cutoff
        c = np.zeros((count, count), dtype=complex)
        for i, (_, rp, rq) in enumerate(modes):
            for j, (_, p, q) in enumerate(modes):
                if rq == q and (rp+p) % 2:
                    c[i, j] += 4*p*rp/(length*(rp*rp-p*p)*sqrt(cutoff))
                if rp == p and (rq+q) % 2:
                    c[i, j] += 1j*4*q*rq/(width*(rq*rq-q*q)*sqrt(cutoff))
        cc = c.conj().T@c
        e = float(np.trace(cc).real/count)
        e1 = float(np.dot(s, np.diag(cc).real)/count)
        r = float(np.mean(s))
        q2, q3 = float(np.mean(s*s)), float(np.mean(s*s*s))
        trace3 = 1+a**3*q3+3*a*e+3*a*a*e1
        upper = 1+a**3+d*(1-r)
        require(e <= 1-r+1e-10, "Rectangle overlap diagnostic failed")
        require(e1 <= (1-q2)/2+1e-10, "Weighted overlap diagnostic failed")
        require(trace3 <= upper+1e-10, "Rectangle cubic diagnostic failed")
        require(np.linalg.eigvalsh(np.diag(s)-cc)[0] > -1e-9,
                "Gram positivity diagnostic failed")
        gram = np.block([[np.eye(count), sqrt(a)*c],
                         [sqrt(a)*c.conj().T, a*np.diag(s)]])
        direct = float(np.trace(gram@gram@gram).real/count)
        require(abs(direct-trace3) < 1e-9, "Block cubic formula diagnostic failed")
        t = cutoff/(4*pi*count)  # These rectangles have area one.
        print(f"{aspect:7g} {count:3d} {r:10.7f} {e:10.7f} "
              f"{trace3:11.7f} {upper:11.7f} {t:10.5f}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--darboux", action="store_true",
                        help="run the independent exact left-sum certificate")
    parser.add_argument("--diagnostics", action="store_true",
                        help="run nonrigorous finite rectangle-matrix checks")
    args = parser.parse_args()
    exact_certificate()
    if args.darboux:
        darboux_certificate()
    if args.diagnostics:
        rectangle_diagnostics()


if __name__ == "__main__":
    main()
