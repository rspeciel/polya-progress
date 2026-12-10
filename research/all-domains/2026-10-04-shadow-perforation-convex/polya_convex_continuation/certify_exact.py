"""Exact arithmetic supporting the convex continuation.

Standard library only. This checks finite algebra and rational certificates;
it does not purport to verify the analytic bracketing or Bergman identities.
Run: python3 -B certify_exact.py
"""
from fractions import Fraction as F
from pathlib import Path
from math import factorial
import json


def atan_bounds(q: F, terms: int = 20) -> tuple[F, F]:
    if not 0 < q < 1:
        raise ValueError('q must be in (0,1)')
    s = sum(((-1)**n * q**(2*n+1) / (2*n+1) for n in range(terms)), F(0))
    nxt = (-1)**terms * q**(2*terms+1) / (2*terms+1)
    return min(s, s+nxt), max(s, s+nxt)


def bessel_normalized_bounds(q: F, order: int, terms: int = 20) -> tuple[F, F]:
    # J0(sqrt(q)) if order=0; 2*J1(sqrt(q))/sqrt(q) if order=1.
    t=q/4
    if order not in (0,1) or t >= (terms+1)*(terms+order+1):
        raise ValueError('invalid order or insufficient tail length')
    s=sum(((-t)**n/F(factorial(n)*factorial(n+order)) for n in range(terms)),F(0))
    nxt=(-t)**terms/F(factorial(terms)*factorial(terms+order))
    return min(s,s+nxt),max(s,s+nxt)


def main() -> None:
    a_lo, a_hi = atan_bounds(F(1,5))
    b_lo, b_hi = atan_bounds(F(1,239))
    pi_lo, pi_hi = 16*a_lo-4*b_hi, 16*a_hi-4*b_lo
    assert F(31,10) < pi_lo < pi_hi < F(22,7)
    assert pi_hi*pi_hi < 10
    assert F(49,20)**2 > 6
    assert F(10,3)**2 > 10
    assert F(31,40)-F(3,10)*F(49,20)+F(3,10) == F(17,50) > F(1,3)

    # Coarse Bessel enclosures used to reject the cut/mean bridge on the disk.
    assert bessel_normalized_bounds(F(57,10),0)[0] > 0
    assert bessel_normalized_bounds(F(6),0)[1] < 0
    assert bessel_normalized_bounds(F(14),1)[0] > 0
    assert bessel_normalized_bounds(F(15),1)[1] < 0
    t=F(7,2)
    p5=1-t/2+t*t/12-t**3/144+t**4/2880-t**5/86400
    assert p5 > 0 and -F(1,6)+t**3/720 < 0
    assert F(4,5)+F(8,14) < F(30,19)
    assert F(57,10)*(1-F(2)/F(31,10))/4 > F(1,2)

    # Verify the rounding/completed-square step on a rational parameter grid.
    # This supplements, but does not replace, its symbolic proof.
    rounding_checks = 0
    for a in [F(9)+F(i,7) for i in range(701)]:
        for d in [a, a+F(1,3), 2*a, 10*a]:
            x = d*(F(1,6)-F(1,2)/a)
            m = (x+F(1,2)).numerator // (x+F(1,2)).denominator
            v = F(m)/d
            assert m >= 1 and 0 < v <= F(1,6)
            phi = 4*(a*v+1)*(F(1,3)-v)
            completed = (a+3)**2/(9*a)-4*a*(v-(F(1,6)-F(1,2)/a))**2
            assert phi == completed
            assert phi >= a/F(9)+F(2,3)
            rounding_checks += 1

    # Rectangle (0,100)x(0,1), complete cut k=111.
    # p_m is bounded below using coth x >= 1/x+x/3-x^3/45
    # and pi^2 < 10, while dropping the other positive boundary term.
    L, k = 100, 111
    top = F(k*k,L*L)
    assert 1+top < 4
    lhs_upper = F(22,7)*L*(1+top)
    rhs_lower = F(0)
    for m in range(1,k+1):
        t = F(m*m,L*L)
        p_lower = (F(4,5)+F(2,3)*t-t*t/F(9))/(1+t)**2
        assert p_lower > 0
        rhs_lower += 4*p_lower*(1+(1+top)/(1+t))
    rectangle_margin = rhs_lower-lhs_upper
    assert rectangle_margin > 6

    # Trapezoid with vertices (0,0),(100,0),(100,9/10),(0,1).
    # E=4*pi^2. Its inner rectangle supplies 166 eigenvalues below E.
    epsilon = F(1,1000)
    w_lower = F(999,1000)
    assert (1+epsilon*epsilon)**2 > 1+epsilon*epsilon
    assert F(2)/(2+epsilon+epsilon*epsilon) > w_lower
    assert F(166,100)**2+F(10,9)**2 < 4
    assert F(26,15)**2 > 3
    strip_upper = F(95)*F(26,15)/(w_lower*w_lower)
    assert strip_upper < 165
    assert strip_upper+F(1,2) < 166
    # The coefficient of linear growth in the infinite trapezoid family is positive.
    assert F(224,81)-F(1083,400) == F(1877,32400) > 0
    # The new width criterion applies at the displayed trapezoid energy.
    assert 2*pi_hi < F(95,9)+F(2,3)

    result = {
        'status': 'all exact rational checks passed',
        'pi_enclosure': {'lower': str(pi_lo), 'upper': str(pi_hi)},
        'rounding_checks': rounding_checks,
        'rectangle': {
            'sides': [100,1], 'complete_cut': 111,
            'E_over_pi_squared': str(1+top),
            'certified_claim': '4*B_k-E*R_k > 6',
            'rational_margin_decimal_diagnostic': float(rectangle_margin),
            'margin_numerator': str(rectangle_margin.numerator),
            'margin_denominator': str(rectangle_margin.denominator)
        },
        'trapezoid': {
            'vertices': [['0','0'],['100','0'],['100','9/10'],['0','1']],
            'area': '95', 'E_over_pi_squared': '4',
            'certified_lower_count': 166,
            'inradius_strip_sum_upper': str(strip_upper),
            'certified_claim': 'inradius strip sum + 1/2 < 166',
            'width_Polya_criterion': 'passed, using the vertical width 1'
        }
    }
    out = Path(__file__).with_name('exact_checks.json')
    out.write_text(json.dumps(result, indent=2))
    print(json.dumps({
        'status': result['status'], 'rounding_checks': rounding_checks,
        'rectangle_certified_gap': '> 6',
        'rectangle_rational_gap_approximation': float(rectangle_margin),
        'trapezoid_lower_count': 166,
        'trapezoid_strip_sum_plus_half_upper': float(strip_upper+F(1,2))
    }, indent=2))


if __name__ == '__main__':
    main()
