#!/usr/bin/env python3
"""Certify failure of a propagating-half-channel interaction budget.

This is NOT a counterexample to Polya.  Exact concentric parameters are
k=5243/100, mu=r*k=19/10, r=190/5243.  We certify that the annulus and outer
disk both have 662 Dirichlet eigenvalues <= k^2, whereas the phase loss of
the inner disk is >201/100.  Consequently N_ann-D(k)+loss(mu)>201/100>3/2,
contradicting a proposed bound (2*floor(mu)+1)/2 on this signed interaction.

All sign decisions use outward-rounded interval arithmetic and convergent
Bessel power series with explicit tails. The series-tail pattern extends
the project's compact_core_scalar_obstruction.py to every integer order.
No floating-point Bessel call is used. See RESULT.md for the analytical
completion, including every omitted angular order.

Run with Python 3 and mpmath. The program prints a JSON receipt; it creates
no files. Primary formulas: DLMF 10.2.2, 10.8.1, 10.5.2 and 10.21.
"""
from __future__ import annotations

from fractions import Fraction
from math import factorial
import json
import argparse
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


def bessel_enclosure(t: Any, n: int, terms: int = 220) -> tuple[Any, Any]:
    """Integer J_n and Y_n; geometric and harmonic-weighted tail bounds."""
    a = t*t/4
    b = (t/2)**n/factorial(n)
    harmonic = sum((iv.mpf(1)/j for j in range(1, n+1)), iv.mpf(0))
    j_sum, h_sum = b, harmonic*b
    for ell in range(1, terms+1):
        b = -b*a/(ell*(n+ell))
        harmonic += iv.mpf(1)/ell+iv.mpf(1)/(n+ell)
        j_sum += b
        h_sum += harmonic*b
    first = abs(b)*a/((terms+1)*(n+terms+1))
    rho = a/((terms+2)*(n+terms+2))
    require(0 < rho and rho < 1, "Invalid geometric tail ratio.")
    j_tail = first/(1-rho)
    # H_l+H_(n+l) <= n+2*l, including the complete omitted tail.
    h_tail = first*((n+2*(terms+1))/(1-rho)+2*rho/(1-rho)**2)
    j_sum += iv.mpf([-1, 1])*j_tail
    h_sum += iv.mpf([-1, 1])*h_tail
    finite = sum((iv.mpf(factorial(n-j-1))/factorial(j)*(t/2)**(2*j-n)
                  for j in range(n)), iv.mpf(0))
    y_sum = (-finite+2*(iv.ln(t/2)+iv.euler)*j_sum-h_sum)/iv.pi
    return j_sum, y_sum


def replay(precision: int, numerator: int = 5243,
           terminal_order: int = 53, expected_count: int = 662) -> dict[str, Any]:
    iv.dps = precision
    k, mu = iv.mpf(numerator)/100, iv.mpf(19)/10
    outer = [bessel_enclosure(k, n) for n in range(terminal_order+1)]
    inner = [bessel_enclosure(mu, n) for n in range(terminal_order+1)]
    signs = [strict_sign(j) for j, _ in outer]
    require(signs[-1] == 1 and k < terminal_order,
            "Terminal angular barrier failed.")
    require(mu*mu/4 < 1, "Inner no-zero alternating-series bound failed.")
    require(all(j > 0 for j, _ in inner), "Inner positive J check failed.")

    # Adjacent-order Bessel zeros interlace. Their counts differ by 0 or 1,
    # and the sign determines parity. Order 53 has no root below k<53.
    radial = [0]*(terminal_order+1)
    for n in range(terminal_order-1, -1, -1):
        radial[n] = radial[n+1]+int(signs[n] != signs[n+1])
    disk_count = radial[0]+2*sum(radial[1:])
    require(disk_count == expected_count, "Unexpected exact disk count.")

    # q=-cot(phi) increases on (0,pi). With phi_n(mu) in (0,pi),
    # q_n(k)>q_n(mu) says the outer residual phase exceeds the inner
    # phase. Thus subtraction loses no integer crossing in each channel.
    lower_q_margin = iv.mpf(9)/100
    for n in range(terminal_order):
        jo, yo = outer[n]
        ji, yi = inner[n]
        require(yo/jo-yi/ji > lower_q_margin,
                f"Annular phase comparison failed in order {n}.")

    partial_loss = sum(((1 if n == 0 else 2)*iv.atan2(j, -y)/iv.pi
                        for n, (j, y) in enumerate(inner[:6])), iv.mpf(0))
    require(partial_loss > iv.mpf(201)/100,
            "Six-channel lower bound on the positive total loss failed.")
    exact_k, exact_mu = Fraction(numerator, 100), Fraction(19, 10)
    return {
        "status": "Half-channel interaction budget refuted; not a Polya counterexample.",
        "k": str(exact_k), "mu": str(exact_mu),
        "r": str(exact_mu/exact_k),
        "outer_disk_count": disk_count,
        "annulus_count": disk_count,
        "terminal_angular_order": terminal_order,
        "radial_counts_through_terminal_order": radial,
        "outer_J_signs_through_terminal_order": signs,
        "all_q_differences_below_terminal_order_exceed": "9/100",
        "loss_orders_0_through_5_strictly_exceeds": "201/100",
        "full_loss_strictly_exceeds": "201/100",
        "proposed_budget": "3/2",
        "interaction_minus_budget_strictly_exceeds": "51/100",
        "omitted_orders": "No eigenvalues by angular barrier; phase-loss summands positive.",
        "series_terms_per_order": 220,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compact", action="store_true",
                        help="Use k=841/100, terminal order 9 and count 12.")
    args = parser.parse_args()
    parameters = (841, 9, 12) if args.compact else (5243, 53, 662)
    first, second = replay(160, *parameters), replay(220, *parameters)
    require(first == second, "Independent-precision receipts disagree.")
    first["replayed_decimal_precisions"] = [160, 220]
    print(json.dumps(first, indent=2))


if __name__ == "__main__":
    main()
