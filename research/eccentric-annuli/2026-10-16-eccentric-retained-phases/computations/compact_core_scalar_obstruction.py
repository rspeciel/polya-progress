#!/usr/bin/env python3
"""Certify an obstruction to the scalar-threshold strengthening.

This is NOT a counterexample to Polya's inequality. It disproves the proposed
sufficient inequality inf_v(C_v(k)-C_v(mu)) < (k*k-mu*mu)/4, even if all real
v are permitted. The geometric Bessel translation is not replaced by the
permutation below in any assertion about an annulus.

Exact parameters: k=77/20, mu=131/50, r=mu/k=262/385.
Certified result: inf_{v in R}(C_v(k)-C_v(mu))=2,
whereas (k*k-mu*mu)/4=79581/40000 < 2.

C_v(t) counts positive zeros, inclusively through t, of Y_m-v*J_m, summed
over integer m. Away from thresholds and J zeros, C_v(t)=D(t)+p_v(t),
where p_v(t)=#{m:Y_m(t)/J_m(t)>v}. Inclusive endpoints replace > by >=.

Analytic completion of the finite certificate
--------------------------------------------
Let q_m=Y_m/J_m and define sigma(0)=0, sigma(m)=m for |m|>=6,
sigma(1)=2, sigma(2)=3, sigma(3)=4, sigma(4)=5, sigma(5)=1,
and sigma(-m)=-sigma(m). The code certifies strict inequalities
q_sigma(m)(k)>q_m(mu), m=0,...,5, and checks D(k)=3,D(mu)=1.

For m>=4 and mu<=t<=k, the defining alternating series for J_m(t)
has decreasing absolute terms: its first ratio is at most
(k*k/4)/(m+1)<1. Hence J_m(t)>0. The Wronskian identity gives
q_m'(t)=2/(pi*t*J_m(t)^2)>0. This completes the permutation comparison
for ALL omitted orders |m|>=6, without a numerical truncation assumption.

For every finite real v, the relevant superlevel counts are finite because
q_m(t) tends to -infinity as m tends to infinity. The permutation comparison
therefore implies p_v(k)>=p_v(mu), including threshold equalities.
At v=1, the code certifies q_m(k)<1 and q_m(mu)<1 for m=0,...,6.
For the omitted orders, the adjacent-order Wronskian identity gives
q_(m+1)(t)-q_m(t)=-2/(pi*t*J_m(t)*J_(m+1)(t))<0.
Thus both p_1 counts vanish, establishing the exact infimum 2.

D(t) is certified using adjacent-order zero interlacing and J signs.
J_6 has no zero on (0,k], by the same alternating-series argument.

Primary formulas: https://dlmf.nist.gov/10.5 ; /10.6 ; /10.8 ; /10.21.
All evaluated special functions use convergent power series with explicitly
bounded tails in mpmath's outward-rounded interval context. No sampled grid
or floating-point Bessel evaluation is used for a sign decision.

Run: python compact_core_scalar_obstruction.py
Requires Python 3 and mpmath. Creates no auxiliary files.
"""
from __future__ import annotations

from fractions import Fraction
import json
from typing import Any

from mpmath import iv


def require(condition: Any, message: str) -> None:
    if not condition:
        raise ArithmeticError(message)


def strict_sign(value: Any) -> int:
    if value > 0:
        return 1
    if value < 0:
        return -1
    raise ArithmeticError(f"Undetermined sign: {value}")


def initial_values(t: Any, n: int, terms: int = 100) -> tuple[Any, Any]:
    """Enclose J_n,Y_n for n=0,1 using explicit integer-order series tails."""
    require(n in (0, 1), "Unsupported initial order.")
    a = t*t/4
    b = (t/2)**n
    harmonic = iv.mpf(n)
    j_sum = b
    h_sum = harmonic*b
    for ell in range(1, terms+1):
        b = -b*a/(ell*(n+ell))
        harmonic += iv.mpf(1)/ell + iv.mpf(1)/(n+ell)
        j_sum += b
        h_sum += harmonic*b
    first = abs(b)*a/((terms+1)*(n+terms+1))
    rho = a/((terms+2)*(n+terms+2))
    require(0 < rho and rho < 1, "Invalid tail ratio.")
    j_tail = first/(1-rho)
    h_tail = first*((n+2*(terms+1))/(1-rho)+2*rho/(1-rho)**2)
    j_sum += iv.mpf([-1, 1])*j_tail
    h_sum += iv.mpf([-1, 1])*h_tail
    finite = iv.mpf(0) if n == 0 else 2/t
    y_sum = (-finite+2*(iv.ln(t/2)+iv.euler)*j_sum-h_sum)/iv.pi
    return j_sum, y_sum


def values(t: Any, maximum_order: int = 6) -> tuple[list[Any], list[Any]]:
    j0, y0 = initial_values(t, 0)
    j1, y1 = initial_values(t, 1)
    js, ys = [j0, j1], [y0, y1]
    for n in range(1, maximum_order):
        js.append(2*n/t*js[-1]-js[-2])
        ys.append(2*n/t*ys[-1]-ys[-2])
    return js, ys


def disk_count(js: list[Any]) -> int:
    signs = [strict_sign(j) for j in js]
    require(signs[-1] == 1, "Incorrect terminal J sign.")
    radial = [0]*len(js)
    for n in range(len(js)-2, -1, -1):
        radial[n] = radial[n+1]+int(signs[n] != signs[n+1])
    return radial[0]+2*sum(radial[1:])


def replay(precision: int) -> dict[str, Any]:
    iv.dps = precision
    k, mu = iv.mpf(77)/20, iv.mpf(131)/50
    jo, yo = values(k)
    ji, yi = values(mu)
    qo = [y/j for j, y in zip(jo, yo)]
    qi = [y/j for j, y in zip(ji, yi)]
    sigma = [0, 2, 3, 4, 5, 1]
    lower_margins = [Fraction(4), Fraction(3, 1000), Fraction(3, 20),
                     Fraction(4, 5), Fraction(7), Fraction(76)]
    for m, image in enumerate(sigma):
        bound = lower_margins[m]
        require(qo[image]-qi[m] > iv.mpf(bound.numerator)/bound.denominator,
                f"Permutation comparison failed at order {m}.")
    require(all(q < 1 for q in qo+qi), "Threshold-one comparison failed.")
    require(k*k/20 < 1, "Uniform alternating-series condition failed.")
    require(disk_count(jo) == 3 and disk_count(ji) == 1,
            "Disk counts do not match the claim.")
    exact_k, exact_mu = Fraction(77, 20), Fraction(131, 50)
    area_term = (exact_k**2-exact_mu**2)/4
    require(area_term == Fraction(79581, 40000) and area_term < 2,
            "Incorrect exact area term.")
    return {
        "status": "Scalar strengthening disproved; not a Polya counterexample.",
        "k": str(exact_k), "mu": str(exact_mu), "r": str(exact_mu/exact_k),
        "disk_counts": [3, 1],
        "permutation_images_of_0_through_5": sigma,
        "strict_difference_lower_bounds": [str(b) for b in lower_margins],
        "exact_infimum_over_all_real_thresholds": 2,
        "exact_area_term": str(area_term),
        "exact_excess": str(2-area_term),
        "threshold_one_attains_infimum": True,
        "omitted_orders": "Covered analytically by the Wronskian identities.",
    }


def main() -> None:
    first, second = replay(80), replay(120)
    require(first == second, "The independent-precision replays disagree.")
    first["replayed_decimal_precisions"] = [80, 120]
    print(json.dumps(first, indent=2))


if __name__ == "__main__":
    main()
