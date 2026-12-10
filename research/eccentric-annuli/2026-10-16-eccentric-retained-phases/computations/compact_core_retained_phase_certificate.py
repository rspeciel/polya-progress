#!/usr/bin/env python3
"""Validate the retained-phase counting bound at a scalar-method obstruction.

This is NOT a proof of Polya's inequality for every eccentric annulus.
It verifies a test of the following strengthened boundary-index estimate:

 N_{r,d}(k^2) <= F(k)-F(mu)
       - (1/(3*pi))*||C(k) T_x - T_x C(mu)||_HS^2,
 mu=r*k, x=d*k, C_m(t)=(Y_m(t)-i*J_m(t))/(Y_m(t)+i*J_m(t)),
 F(t)=D(t)+sum_m (1/2+atan(Y_m(t)/J_m(t))/pi).

The finite-dimensional inequality behind this estimate is
 n_-(A-B) >= Tr f(B)-Tr f(A)
               +(1/(3*pi))*||C(A)-C(B)||_HS^2.
Here f(s)=1/2+atan(s)/pi and C(A)=(A-iI)(A+iI)^(-1).
It follows by retaining the principal relative Cayley eigenphases and using
 phi >= (4/3)*(1-cos(phi)), 0<=phi<2*pi. A Fourier-compression/form-core
 argument transfers it to the annulus boundary-index identity.

Because |(T_x)_(mn)|^2=J_(m-n)(x)^2 and sum_l J_l(x)^2=1, a lower bound
valid for EVERY integer shift l in
 norm_l^2 = sum_m |C_m(k)-C_(m-l)(mu)|^2
is also a lower bound for the Hilbert-Schmidt norm above, for every x.

At k=77/20, mu=131/50 this code certifies
 F(k)-F(mu) < 1303/500,
 inf_(l in Z) norm_l^2 > 57/5,
 F(k)-F(mu) -(1/(3*pi))*inf_l norm_l^2 < 7/5.
Thus N_{262/385,d}((77/20)^2)<=1 for every admissible displacement.
The earlier scalar-threshold method only gives 2 at these same parameters.

All numerical signs use outward-rounded mpmath interval arithmetic. Integer
Bessel functions are evaluated by convergent power series with explicit
remainders, followed by the exact recurrence. No unbounded angular or shift
truncation is used. All shifts outside the finite overlap have zero finite
cross term; their infinite tails are bounded uniformly by the same estimate.

Tail proof: for n>=M, J_n(t)>0 and J_n(t)<=(t/2)^n/n! by the alternating
series. If Y_M,Y_(M+1)<0 and |Y_(M+1)|/|Y_M|>=M/t>1, recurrence proves
 |Y_(n+1)|/|Y_n|>=n/t for n>=M. Thus |J_n/Y_n| is bounded by a sequence
with successive ratio t^2/(2*n*(n+1)). The geometric sum bounds both
sum f(Y/J) and the l1 tail of C-I. For the latter tail bounds qa,qb,
full squared distance is at least the finite squared distance -4*(qa+qb),
since the omitted cross terms have absolute value at most 2*(qa+qb).

Primary formulas: https://dlmf.nist.gov/10.5 ; /10.6 ; /10.8 ; /10.21 ; /10.23.
Run: python compact_core_retained_phase_certificate.py
Requires Python 3 and mpmath. Writes no auxiliary files.
"""
from __future__ import annotations

from fractions import Fraction
import json
import math
from typing import Any

from mpmath import iv


def require(condition: Any, message: str) -> None:
    if not condition:
        raise ArithmeticError(message)


def strict_sign(x: Any) -> int:
    if x > 0:
        return 1
    if x < 0:
        return -1
    raise ArithmeticError(f"Sign not certified: {x}")


def initial_values(t: Any, n: int, terms: int = 150) -> tuple[Any, Any]:
    require(n in (0, 1), "Initial order must be 0 or 1.")
    a = t*t/4
    b = (t/2)**n
    harmonic = iv.mpf(n)
    js, hs = b, harmonic*b
    for ell in range(1, terms+1):
        b = -b*a/(ell*(n+ell))
        harmonic += iv.mpf(1)/ell + iv.mpf(1)/(n+ell)
        js += b
        hs += harmonic*b
    first = abs(b)*a/((terms+1)*(n+terms+1))
    rho = a/((terms+2)*(n+terms+2))
    require(0 < rho and rho < 1, "Series-tail ratio is invalid.")
    jt = first/(1-rho)
    ht = first*((n+2*(terms+1))/(1-rho)+2*rho/(1-rho)**2)
    js += iv.mpf([-1, 1])*jt
    hs += iv.mpf([-1, 1])*ht
    finite = iv.mpf(0) if n == 0 else 2/t
    ys = (-finite+2*(iv.ln(t/2)+iv.euler)*js-hs)/iv.pi
    return js, ys


def data(t: Any, M: int = 20) -> dict[str, Any]:
    j0, y0 = initial_values(t, 0)
    j1, y1 = initial_values(t, 1)
    js, ys = [j0, j1], [y0, y1]
    for n in range(1, M+1):
        js.append(2*n/t*js[-1]-js[-2])
        ys.append(2*n/t*ys[-1]-ys[-2])
    require(t*t/(4*(M+1)) < 1, "Alternating-series onset failed.")
    require(ys[M] < 0 and ys[M+1] < 0, "Negative Y tail not certified.")
    require(abs(ys[M+1])/abs(ys[M]) >= M/t and M/t > 1,
            "Y-growth induction cannot start.")
    signs = [strict_sign(j) for j in js[:M+1]]
    require(signs[-1] == 1, "Terminal J sign failed.")
    radial = [0]*(M+1)
    for n in range(M-1, -1, -1):
        radial[n] = radial[n+1]+int(signs[n] != signs[n+1])
    D = radial[0]+2*sum(radial[1:])
    Ffinite = iv.mpf(D)
    a = {}
    for n in range(-M, M+1):
        j, y = js[abs(n)], ys[abs(n)]
        q = y/j
        Ffinite += iv.mpf(1)/2 + iv.atan2(q, iv.mpf(1))/iv.pi
        denom = j*j+y*y
        a[n] = (-2*j*j/denom, -2*j*y/denom)
    n = M+1
    first_ratio = (t/2)**n/math.factorial(n)*t/(M*abs(ys[M]))
    rho = t*t/(2*n*(n+1))
    require(0 < rho and rho < 1, "Angular-tail ratio failed.")
    ratio_sum = first_ratio/(1-rho)  # only positive orders n>M
    Ftail = 2*ratio_sum/iv.pi
    l1tail = 4*ratio_sum
    require(l1tail < iv.mpf(1)/10**20, "Unexpectedly large angular tail.")
    return {"D": D, "Ffinite": Ffinite, "Ftail": Ftail,
            "a": a, "l1tail": l1tail, "M": M}


def replay(precision: int) -> dict[str, Any]:
    iv.dps = precision
    k, mu = iv.mpf(77)/20, iv.mpf(131)/50
    outer, inner = data(k), data(mu)
    require(outer["D"] == 3 and inner["D"] == 1, "Disk counts failed.")
    Fupper = outer["Ffinite"]+outer["Ftail"]-inner["Ffinite"]
    require(Fupper < iv.mpf(1303)/500, "F-difference upper bound failed.")
    a, b = outer["a"], inner["a"]
    M = outer["M"]
    self_norms = sum(ar*ar+ai*ai for ar, ai in a.values())
    self_norms += sum(br*br+bi*bi for br, bi in b.values())
    tail_loss = 4*(outer["l1tail"]+inner["l1tail"])
    target_norm = iv.mpf(57)/5
    for shift in range(-2*M, 2*M+1):
        cross = iv.mpf(0)
        for n, (ar, ai) in a.items():
            if n-shift in b:
                br, bi = b[n-shift]
                cross += ar*br+ai*bi
        lower = self_norms-2*cross-tail_loss
        require(lower > target_norm, f"Shift {shift} failed.")
    require(self_norms-tail_loss > target_norm,
            "The uniform disjoint-support shift test failed.")
    count_upper = iv.mpf(1303)/500-target_norm/(3*iv.pi)
    require(count_upper < iv.mpf(7)/5, "Final count bound failed.")
    area = (Fraction(77, 20)**2-Fraction(131, 50)**2)/4
    require(Fraction(7, 5) < area < 2, "Exact area comparison failed.")
    return {
        "status": "A certified retained-phase test, not the full theorem.",
        "k": "77/20", "mu": "131/50", "r": "262/385",
        "disk_counts": [3, 1],
        "F_difference_strict_upper_bound": "1303/500",
        "all_integer_shift_squared_distance_strict_lower_bound": "57/5",
        "all_displacement_count_strict_upper_bound": "7/5",
        "inclusive_integer_count_upper_bound": 1,
        "area_term": str(area),
        "angular_cutoff": M,
        "finite_shifts_checked": 4*M+1,
        "remaining_shifts": "Uniform disjoint-support test plus l1 tail bound.",
        "each_C_minus_I_l1_tail_strictly_less_than": "1/10^20",
    }


def main() -> None:
    a, b = replay(100), replay(160)
    require(a == b, "Precision replays disagree.")
    a["replayed_decimal_precisions"] = [100, 160]
    print(json.dumps(a, indent=2))


if __name__ == "__main__":
    main()
