#!/usr/bin/env python3
"""Exact origin-disk screen for the whole adjacent-frequency simplex.

THEOREM VERIFIED BY THIS FINITE CERTIFICATE.  For every integer m >= 24,
every a,b >= 0 with a+b < 1, and every 1 <= k <= 139, the domain

    f(D),  f(z)=z+a*z**(m+1)/(m+1)+b*z**(m+2)/(m+2),

satisfies area(f(D))*lambda_k(f(D)) > 4*pi*k.

ANALYTIC REDUCTION.  The segment estimate from Note 29 makes f bi-Lipschitz
and injective. Its area/pi is alpha=1+a*a/(m+1)+b*b/(m+2), and its image
is contained in the origin disk of radius R=1+a/(m+1)+b/(m+2). Thus
area*lambda_k/(4*pi*k) >= (alpha/R**2)*nu_k/(4*k), where nu_k is the
unit-disk Dirichlet spectrum, with multiplicities.

Write a=t*u, b=t*(1-u). Put p=u/(m+1)+(1-u)/(m+2) and
q=u*u/(m+1)+(1-u)**2/(m+2). Since q<=p, the derivative with respect
to t of (1+t*t*q)/(1+t*p)**2 is 2*(t*q-p)/(1+t*p)**3 <= 0 for
0<=t<=1. The infimum on the closed simplex is therefore on a+b=1.
On that edge, direct differentiation gives the unique minimum at
a=(m+3)/(2*m+5), b=(m+2)/(2*m+5), with value

    C_m=2*(m+1)*(m+2)/((2*m+3)*(m+3)).

Moreover C_(m+1)-C_m equals
2*(m+2)*(3*m+7)/((2*m+5)*(m+4)*(2*m+3)*(m+3)) > 0.
Consequently it suffices to prove nu_k > 4*k/C_24 for 1<=k<=139.

EXACT DISK COUNT.  This script adapts the rational alternating Bessel
series in computations/29_disk_count_certificate.py. At E>0 the signs
of S_l(E)=sum_j (-E/4)**j*l!/(j!*(l+j)!) are those of J_l(sqrt(E)).
Once term magnitudes decrease, consecutive partial sums enclose S_l.
Both truncation indices N=80 and N=160 must yield the same strict sign at
every point; their consecutive partial sums contain 81/82 and 161/162 terms.

Every order has no zero for 0<x<=1: the normalized alternating series
has first two terms 1-x*x/(4*(l+1)) >= 3/4, and its remaining paired
tail is nonnegative. For l>=1, y=sqrt(x)*J_l(x) satisfies
y''+(1-(l*l-1/4)/x**2)*y=0. Integration between adjacent zeros and
the interval Dirichlet Poincare inequality give zero spacing >= pi.
For l=0 and x>=1 the coefficient is <=5/4, giving spacing
>=2*pi/sqrt(5)>2. Each sampling interval, including the final one
from floor(sqrt(E)) to sqrt(E), has length <=1. Zeros are simple by
ODE uniqueness. Sign changes therefore count every radial zero.

For angular orders l>=L=floor(sqrt(E))+1, the polar Rayleigh quotient
is >=l*l>E. Such orders contribute no eigenvalues below E. Order zero
has multiplicity one, and each positive order has multiplicity two.
The script checks N_D(E_k)<k and no endpoint zeros at E_k=4*k/C_24.
This proves nu_k>E_k. It also computes the exact count at k=140,
where this particular origin-disk screen first ceases to prove exclusion.
That failure is not evidence of an actual domain counterexample.

Only integers and Fraction values determine every certificate decision.
No Bessel library, approximate root or floating point input is used.
The artifact contains all sign rows and radial counts needed to inspect
the output; rerunning reconstructs and verifies the rational enclosures.
"""

from __future__ import annotations

import argparse
from fractions import Fraction as F
from functools import lru_cache
import hashlib
import json
from math import isqrt
from pathlib import Path


def C(m: int) -> F:
    assert m >= 1
    return F(2*(m+1)*(m+2), (2*m+3)*(m+3))


@lru_cache(maxsize=None)
def bessel_sign(order: int, energy: F, terms: int) -> int:
    """Strict sign certified by exact consecutive partial-sum bounds."""
    assert order >= 0 and energy > 0
    term = total = F(1)
    for j in range(1, terms+1):
        term *= -energy/F(4*j*(order+j))
        total += term
    ratio = energy/F(4*(terms+1)*(order+terms+1))
    assert 0 < ratio < 1
    following = -term*ratio
    lower, upper = sorted((total, total+following))
    assert lower > 0 or upper < 0, (order, str(energy), terms)
    return 1 if lower > 0 else -1


def exact_disk_count(energy: F):
    assert energy > 1
    root_floor = isqrt(energy.numerator//energy.denominator)
    assert F(root_floor*root_floor) <= energy < F((root_floor+1)**2)
    points = [F(x*x) for x in range(1, root_floor+1)]
    if points[-1] != energy:
        points.append(energy)
    all_rows = []
    for terms in (80, 160):
        rows = [[1]+[bessel_sign(order, E, terms) for E in points]
                for order in range(root_floor+1)]
        all_rows.append(rows)
    assert all_rows[0] == all_rows[1]
    signs = all_rows[0]
    counts = [sum(left != right for left, right in zip(row, row[1:]))
              for row in signs]
    count = counts[0]+2*sum(counts[1:])
    return {
        "energy_exact": str(energy),
        "angular_orders_included": list(range(root_floor+1)),
        "omitted_orders_start": root_floor+1,
        "omitted_orders_energy_lower_bound_exact": str(F((root_floor+1)**2)),
        "sample_squared_radii_exact": ["0"]+[str(point) for point in points],
        "normalized_bessel_sign_rows": signs,
        "radial_counts": counts,
        "disk_count": count,
        "all_endpoint_signs_nonzero": True,
        "both_truncations_agree": True,
    }


def run():
    base_m = 24
    K = 139
    factor = C(base_m)
    assert factor == F(1300, 1377)
    a = F(base_m+3, 2*base_m+5)
    b = F(base_m+2, 2*base_m+5)
    assert a+b == 1
    assert (1+a*a/F(base_m+1)+b*b/F(base_m+2))/(1+a/F(base_m+1)+b/F(base_m+2))**2 == factor
    assert C(base_m+1)-factor == F(2*(base_m+2)*(3*base_m+7),
                                  (2*base_m+5)*(base_m+4)*(2*base_m+3)*(base_m+3))
    cases = []
    for k in range(1, K+2):
        E = F(4*k)/factor
        case = exact_disk_count(E)
        case["rank"] = k
        case["threshold_formula"] = "4*k/C_24"
        case["origin_disk_screen_proves_strict_exclusion"] = case["disk_count"] < k
        if k <= K:
            assert case["origin_disk_screen_proves_strict_exclusion"], (k, case["disk_count"])
        else:
            assert not case["origin_disk_screen_proves_strict_exclusion"]
        cases.append(case)
        if k % 20 == 0:
            print(f"Exact threshold counts checked through rank {k}", flush=True)
    script_path = Path(__file__).resolve()
    return {
        "status": "proved continuum exclusion via exact rational disk counts",
        "theorem": "For all integers m>=24, all a,b>=0 with a+b<1, and all 1<=k<=139, area(f(D))*lambda_k(f(D))>4*pi*k.",
        "map": "f(z)=z+a*z^(m+1)/(m+1)+b*z^(m+2)/(m+2)",
        "scope": "The origin-disk screen does not settle the main high-rank search or the full Polya conjecture.",
        "minimum_frequency": base_m,
        "certified_contiguous_ranks": [1, K],
        "simplex_amplitudes": "a>=0, b>=0, a+b<1",
        "C_m_formula": "2*(m+1)*(m+2)/((2*m+3)*(m+3))",
        "C_24_exact": str(factor),
        "closed_simplex_minimizer_at_m24": [str(a), str(b)],
        "arithmetic": "integers and exact fractions only",
        "bessel_truncations_independently_checked": [80, 160],
        "certificate_script_sha256": hashlib.sha256(script_path.read_bytes()).hexdigest(),
        "first_failure_of_this_screen": {
            "rank": K+1,
            "disk_count_at_screen_threshold": cases[-1]["disk_count"],
            "meaning": "This sufficient comparison no longer proves exclusion; no actual domain violation follows.",
        },
        "all_exact_checks_passed": True,
        "cases": cases,
    }


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description="Verify an exact low-rank universal conformal-family exclusion.")
    parser.add_argument("--output", type=Path, default=here/"data"/"screen_certificate.json")
    args = parser.parse_args()
    results = run()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(results, indent=2)+"\n")
    print("Proved exclusion for every m>=24, a,b>=0 with a+b<1, and rank 1..139.")
    print(f"Exact screen count at rank 140: {results['first_failure_of_this_screen']['disk_count_at_screen_threshold']}")
    print(f"Saved {args.output}")
