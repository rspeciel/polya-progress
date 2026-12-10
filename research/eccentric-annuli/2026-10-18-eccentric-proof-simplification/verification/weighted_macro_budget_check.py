"""Exact rational checks for the macroscopic correlation budget refinement.

The analytic argument is Section 5 of weighted_mixed_macro_proof.tex.
This script checks the rational endpoint bounds used there, as well as
the elementary quantitative input constants that feed the refinement.
It uses the classical strict inequalities 3 < pi < 22/7.
"""

from fractions import Fraction as F


def main():
    # Phase-enclosure sum, equation (3), using arcsin(a)>=a.
    a = F(49, 50)
    s = F(497, 2500)
    assert s*s < 1-a*a
    phase_sum = 5*a/(6*s)-a/3+(3+2*a*a)/(6*500*s**3)
    assert phase_sum == F(24491823691, 6138173650)
    assert phase_sum < 4

    # Evanescent contour and t epsilon(t) < 1/7 for t>=500.
    loglo = sum((-1)**(j+1)*F(1, j*2**j) for j in range(1, 7))
    assert F(11, 10)*loglo-F(5, 12) > F(1, 40)
    assert F(45, 2)**2 > 500
    term = total = F(1)
    for j in range(1, 18):
        term *= F(25, 2*j)
        total += term
    assert total > 236250
    assert F(3, 2*500)-F(1, 40) < 0
    assert F(8, 7)+F(1, 875) < F(6, 5)
    assert 6+23+44+16+F(6, 5) < 91

    # For r>=1/2 the positive derivative-error term is increasing:
    # d log[1/(sqrt(r)(1-r)^(3/2))]/dr
    # = (4r-1)/(2r(1-r)) > 0.
    r0, r1, k0 = F(1, 2), F(5, 6), F(1000)
    assert 4*r0-1 > 0
    derivative_error_sq = F(24)/(k0*r1*(1-r1)**3)
    assert derivative_error_sq == F(31104, 5000)
    assert derivative_error_sq < F(5, 2)**2
    # Using pi>3, the r derivative is therefore strictly positive.
    assert F(9, 5)*3-F(12, 25)-F(5, 2) > 0

    # The normalized bound increases with k. At k=1000 and r=1/2,
    # 4 sqrt(6/1000) < 31/100 follows by exact squaring.
    assert F(16*6, 1000) < F(31, 100)**2
    minimum_lower = (F(98, 25)-F(12, 25)*r0
                     -F(9, 5)*F(22, 7)*(1-r0)
                     -F(31, 100)-F(91, 1000))
    assert minimum_lower == F(3153, 7000)
    assert minimum_lower-F(9, 20) == F(3, 7000) > 0
    print('PASS all rational phase, evanescent, and replacement-loss constants.')
    print('PASS the normalized macroscopic budget bound increases with k and r.')
    print('PASS its lower endpoint value is strictly greater than 3153/7000.')
    print('PASS 3153/7000 = 9/20 + 3/7000 > 9/20.')
    print('Therefore L_l(k,rk) - (9*pi/5)(1-r)k > (9/20)k')
    print('for every integer shift, k>=1000, and 1/2<=r<=5/6.')


if __name__ == '__main__':
    main()
