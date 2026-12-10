#!/usr/bin/env python3
"""Replay two completed checks for the eccentric-annulus investigation.

STATUS: This is NOT a proof of Polya's conjecture for all eccentric annuli.
It certifies a feasibility obstruction for the roadmap's baseline Route A
and the scalar counts used in one all-displacement spectral certificate.
It does not modify the roadmap and does not create auxiliary files.

Requires Python 3 and mpmath. All sign decisions in the certificate use
mpmath's outward-rounded interval context. Ordinary floats only propose an
integer cutoff, which is then checked by interval inequalities.

Analytic comparison used for the spectral certificate
----------------------------------------------------
Let D(t) be the inclusive Dirichlet disk count at energy t**2, and let
P_v(t) count integer orders m (with both signs) for which Y_m(t)/J_m(t)>v.
At energies avoiding disk poles and threshold equalities, put C_v=D+P_v.
Equivalently, C_v(t) counts the positive zeros through t of Y_m-v J_m,
summed over all integer m. The latter definition fixes inclusive endpoints.
For v>=0, and any eccentric annulus with inner radius r and displacement d,

    N_{r,d}(k**2) <= C_v(k)-C_v(r*k).

Indeed, the roadmap's boundary form is congruent on finite sequences to
T* Q(k) T-Q(r*k), with T unitary. Intersect the positive spectral subspace
of Q(r*k)-v with the inverse under T of the nonpositive spectral subspace
of Q(k)-v. Its dimension is at least P_v(r*k)-P_v(k), and the difference
form is strictly negative there. Pulling it back through diag(J_m(r*k))
and applying the obstacle-index identity proves the comparison.
The translation series converges on these finite sequences because d<1;
large-order terms have a geometric factor d**(2*abs(m)), times a polynomial.
Right limits give the endpoint version. For v>=0 the first cylinder zero
exceeds its nonnegative order, so all omitted angular orders contribute zero.

Here v=1, k=2277/10, r=49/50. The verified counts are

    D(k)=12852, P_1(k)=108;
    D(r*k)=12335, P_1(r*k)=128.

Consequently N_{49/50,d}(k**2)<=497 for every 0<=d<1/50. Domain monotonicity
and the exact worst-area check imply strict Polya at rank 513 throughout
49/50 <= r <= 98001/100000, for every admissible displacement. In particular
this certifies the genuinely eccentric box with 9/1000 <= d <= 11/1000.
This example validates a verifier; it is not the missing global cover.

Special-function ingredients
----------------------------
Integer-order power series: https://dlmf.nist.gov/10.8.E1
Three-term recurrence: https://dlmf.nist.gov/10.6.E1
Adjacent-order zero interlacing: https://dlmf.nist.gov/10.21
The omitted-order assertion also follows from Theorem 1.4 of
Filonov--Levitin--Polterovich--Sher, arXiv:2402.06956v2, by taking t down to m.

The J and Y series below are enclosed with explicit geometric tails;
no floating-point Bessel evaluations or sampled parameter grids are used.
"""
from __future__ import annotations

from fractions import Fraction
import json
import math
from typing import Any

from mpmath import iv


def require(condition: Any, message: str) -> None:
    """Reject a failed or indeterminate interval comparison."""
    if not condition:
        raise ArithmeticError(message)


def strict_sign(value: Any) -> int:
    if value > 0:
        return 1
    if value < 0:
        return -1
    raise ArithmeticError(f"The interval does not certify a sign: {value}")


def bessel_initial_values(t: Any, n: int, terms: int = 800) -> tuple[Any, Any]:
    """Enclose J_n(t),Y_n(t) for n=0,1 by convergent power series.

    b_l = (-1)^l (t/2)^(n+2l)/(l!(n+l)!).
    The second sum has coefficient H_l+H_(n+l). For omitted l=L+1+i,
    this coefficient is <= n+2(L+1)+2i, and |b_l| <= B*rho**i.
    Summing those two geometric majorants bounds both infinite tails.
    """
    require(n in (0, 1), "Only orders 0 and 1 are supported here.")
    a = t * t / 4
    b = (t / 2) ** n
    harmonic_sum = iv.mpf(n)
    j_sum = b
    h_sum = harmonic_sum * b
    for ell in range(1, terms + 1):
        b = -b * a / (ell * (n + ell))
        harmonic_sum += iv.mpf(1) / ell + iv.mpf(1) / (n + ell)
        j_sum += b
        h_sum += harmonic_sum * b

    first_omitted = abs(b) * a / ((terms + 1) * (n + terms + 1))
    rho = a / ((terms + 2) * (n + terms + 2))
    require(0 < rho and rho < 1, "The series-tail ratio must lie in (0,1).")
    j_tail = first_omitted / (1 - rho)
    h_tail = first_omitted * (
        (n + 2 * (terms + 1)) / (1 - rho) + 2 * rho / (1 - rho) ** 2
    )
    j_sum += iv.mpf([-1, 1]) * j_tail
    h_sum += iv.mpf([-1, 1]) * h_tail
    finite_term = iv.mpf(0) if n == 0 else 2 / t
    y_value = (
        -finite_term + 2 * (iv.ln(t / 2) + iv.euler) * j_sum - h_sum
    ) / iv.pi
    return j_sum, y_value


def certified_counts(t: Any, threshold: int = 1) -> dict[str, Any]:
    """Certify D(t) and P_threshold(t), with all angular orders accounted for."""
    require(threshold >= 0, "The omitted-order argument requires v>=0.")
    cutoff = math.ceil(float(t.mid))
    require(cutoff - 1 < t and t < cutoff, "Uncertified angular cutoff.")

    j0, y0 = bessel_initial_values(t, 0)
    j1, y1 = bessel_initial_values(t, 1)
    js, ys = [j0, j1], [y0, y1]
    for n in range(1, cutoff):
        js.append((2 * n / t) * js[-1] - js[-2])
        ys.append((2 * n / t) * ys[-1] - ys[-2])

    j_signs = [strict_sign(value) for value in js]
    cylinder_signs = [
        strict_sign(y_value - threshold * j_value)
        for y_value, j_value in zip(ys, js)
    ]
    require(j_signs[cutoff] == 1, "The terminal J sign is incorrect.")
    require(cylinder_signs[cutoff] == -1, "The terminal cylinder sign is incorrect.")

    # N_m-N_(m+1) is 0 or 1 by adjacent-order zero interlacing.
    # Since J_m starts positive at zero, its sign determines that difference.
    radial_counts = [0] * (cutoff + 1)
    for n in range(cutoff - 1, -1, -1):
        radial_counts[n] = radial_counts[n + 1] + int(j_signs[n] != j_signs[n + 1])
    disk_count = radial_counts[0] + 2 * sum(radial_counts[1:])

    positive_orders = [
        n for n in range(cutoff) if j_signs[n] == cylinder_signs[n]
    ]
    threshold_count = sum(1 if n == 0 else 2 for n in positive_orders)

    # A simple rational sign margin, checked for every evaluated order.
    margin = iv.mpf(1) / 100000
    require(all(abs(value) > margin for value in js), "Insufficient J sign margin.")
    require(
        all(abs(y - threshold * j) > margin for y, j in zip(ys, js)),
        "Insufficient cylinder sign margin.",
    )
    return {
        "angular_cutoff": cutoff,
        "disk_count": disk_count,
        "threshold_count": threshold_count,
        "positive_orders": positive_orders,
        "J_signs": j_signs,
        "cylinder_signs": cylinder_signs,
        "certified_absolute_sign_margin_gt": "1/100000",
    }


def route_a_obstruction() -> dict[str, Any]:
    """Disprove the baseline absorption inequality at k=10**27, even with C=0."""
    k = iv.mpf(10) ** 27
    c = 2 * iv.atan2(3, 2) / iv.pi - iv.mpf(1) / 2
    real_cutoff = 4 * iv.ln(k + 2) / iv.ln(iv.mpf(13) / 9)
    harmonic_cutoff = math.ceil(float(real_cutoff.mid))
    require(
        harmonic_cutoff - 1 < real_cutoff and real_cutoff < harmonic_cutoff,
        "Uncertified harmonic cutoff.",
    )
    lhs = iv.mpf(1584) * 64 * harmonic_cutoff**2 / (5 * iv.pi)
    rhs = c * iv.sqrt(k) / 2000
    require(lhs > rhs, "The claimed Route A obstruction was not verified.")
    require(lhs > iv.mpf(2957) * 10**6, "Unexpected lower bound on the cost.")
    require(rhs < iv.mpf(1987) * 10**6, "Unexpected upper bound on the allowance.")
    return {
        "frequency": "10^27",
        "M": harmonic_cutoff,
        "transport_cost_gt": 2957000000,
        "allowed_rhs_lt": 1987000000,
        "conclusion": "Any K0 meeting the roadmap's baseline conditions on its entire ray must exceed 10^27.",
    }


def replay(decimal_precision: int) -> dict[str, Any]:
    iv.dps = decimal_precision
    obstruction = route_a_obstruction()
    k = iv.mpf(2277) / 10
    r_lower = iv.mpf(49) / 50
    outer = certified_counts(k)
    inner = certified_counts(r_lower * k)
    require(
        (
            outer["disk_count"], outer["threshold_count"],
            inner["disk_count"], inner["threshold_count"],
        ) == (12852, 108, 12335, 128),
        "Unexpected certified counts.",
    )
    upper_count = (
        outer["disk_count"] - inner["disk_count"]
        + outer["threshold_count"] - inner["threshold_count"]
    )
    r_upper = Fraction(98001, 100000)
    area_gap = (1 - r_upper**2) * Fraction(2277, 10)**2 - 4 * 513
    require(upper_count == 497, "Unexpected annulus counting bound.")
    require(area_gap > 0, "The worst-area inequality failed.")
    require(Fraction(11, 1000) + r_upper < 1, "The example box is not admissible.")
    return {
        "status": "Completed checks only; not a full proof of Polya for eccentric annuli.",
        "precision_decimal_digits": decimal_precision,
        "route_a_obstruction": obstruction,
        "certificate": {
            "rank": 513,
            "frequency": "2277/10",
            "inner_frequency": "111573/500",
            "radius_interval": ["49/50", "98001/100000"],
            "example_displacement_interval": ["9/1000", "11/1000"],
            "all_admissible_displacements_are_covered": True,
            "annulus_upper_count": upper_count,
            "exact_normalized_gap_lower_bound": str(area_gap),
            "outer": outer,
            "inner": inner,
        },
    }


def main() -> None:
    first = replay(180)
    second = replay(240)
    require(first["certificate"] == second["certificate"], "The two replays disagree.")
    require(
        first["route_a_obstruction"] == second["route_a_obstruction"],
        "The feasibility replays disagree.",
    )
    print(json.dumps(second, indent=2))


if __name__ == "__main__":
    main()
