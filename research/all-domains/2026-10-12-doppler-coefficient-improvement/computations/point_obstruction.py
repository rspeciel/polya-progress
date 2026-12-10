#!/usr/bin/env python3
"""Exact point obstruction for the unchanged October 2 Doppler witness.

Run with Python's standard library only.  The default input is the canonical
October 2 certificate and the default output is point_obstruction.json beside
this script.  No canonical file is changed.  Every analytic comparison uses
fractions.Fraction; decimals in the receipt are explicitly diagnostic.

This checks ONE point, not the global scalar inequality.  It bounds how far
threshold tightening of these fixed splines can improve the coefficient.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from fractions import Fraction as F
import hashlib
import json
from math import isqrt
from pathlib import Path


EXPECTED_SHA256 = (
    "d393ca93a9dfb37786d0386edc7a6896309f2dd901606d91bdd85a220313b2a7"
)
SQRT_BITS = 120
DISPLAY_DENOMINATOR = 10**15
SCALE = 2**30
KNOT_DENOMINATOR = 32
EXPECTED_COST = F(716879970431, 549755813888)


@dataclass(frozen=True)
class Interval:
    lo: F
    hi: F

    def __post_init__(self):
        assert isinstance(self.lo, F) and isinstance(self.hi, F)
        assert self.lo <= self.hi

    @classmethod
    def exact(cls, value):
        value = F(value)
        return cls(value, value)

    def __add__(self, other):
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return Interval(self.lo - other.hi, self.hi - other.lo)

    def __mul__(self, other):
        products = tuple(x * y for x in (self.lo, self.hi)
                         for y in (other.lo, other.hi))
        return Interval(min(products), max(products))

    def __truediv__(self, other):
        assert other.lo > 0, "Only positive denominator intervals are used."
        return self * Interval(1 / other.hi, 1 / other.lo)


def sqrt_interval(value: F) -> Interval:
    """Enclose sqrt(value) using exact integer arithmetic.

    If S=2**SQRT_BITS and n=isqrt(floor(value*S*S)), then
    n*n <= value*S*S < (n+1)*(n+1).  Verify both comparisons explicitly.
    """
    assert value >= 0
    scale = 2**SQRT_BITS
    n = isqrt(value.numerator * scale * scale // value.denominator)
    answer = Interval(F(n, scale), F(n + 1, scale))
    assert answer.lo**2 <= value < answer.hi**2
    return answer


def spline_at(values, x: F, zero_after_last: bool) -> F:
    """Exact piecewise-linear value with knots i/32 and values N_i/2**30."""
    assert x >= 0
    i = x.numerator * KNOT_DENOMINATOR // x.denominator
    if i >= len(values) - 1:
        return F(0 if zero_after_last else values[-1], SCALE)
    fraction = KNOT_DENOMINATOR * x - i
    assert 0 <= fraction < 1
    return ((1 - fraction) * values[i] + fraction * values[i + 1]) / SCALE


def spline_interval(values, argument: Interval, zero_after_last=True) -> Interval:
    """A linear spline attains its extrema at endpoints or enclosed knots."""
    assert argument.lo >= 0
    extrema = [spline_at(values, argument.lo, zero_after_last),
               spline_at(values, argument.hi, zero_after_last)]
    first = max(0, argument.lo.numerator * KNOT_DENOMINATOR
                // argument.lo.denominator)
    last = min(len(values), argument.hi.numerator * KNOT_DENOMINATOR
               // argument.hi.denominator + 2)
    for i in range(first, last):
        knot = F(i, KNOT_DENOMINATOR)
        if argument.lo <= knot <= argument.hi:
            extrema.append(F(values[i], SCALE))
    return Interval(min(extrema), max(extrema))


def g_interval(values, argument: Interval) -> Interval:
    """Enclose g(r)=r**3 W(r), extended by zero to r<=0.

    All spline values are nonnegative.  No log-concavity or floating-point
    square-root claim is needed.  If the interval crosses zero, clipping its
    lower endpoint to zero also includes the identically zero branch.
    """
    if argument.hi <= 0:
        return Interval.exact(0)
    argument = Interval(max(F(0), argument.lo), argument.hi)
    cube = Interval(argument.lo**3, argument.hi**3)
    return cube * spline_interval(values, argument)


def strict_decimal_enclosure(value: Interval) -> Interval:
    """Return strict rational outer bounds with a fixed decimal denominator."""
    scale = DISPLAY_DENOMINATOR
    lower_int = value.lo.numerator * scale // value.lo.denominator
    upper_int = -((-value.hi.numerator * scale) // value.hi.denominator)
    lo, hi = F(lower_int, scale), F(upper_int, scale)
    if lo == value.lo:
        lo -= F(1, scale)
    if hi == value.hi:
        hi += F(1, scale)
    assert lo < value.lo <= value.hi < hi
    return Interval(lo, hi)


def rational_record(value: F):
    return {"numerator": value.numerator, "denominator": value.denominator,
            "diagnostic_decimal": float(value)}


def interval_record(value: Interval):
    return {"strict_lower": rational_record(value.lo),
            "strict_upper": rational_record(value.hi)}


def main():
    script = Path(__file__).resolve()
    research = script.parents[2]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--certificate", type=Path, default=(
        research / "2026-10-02-doppler-frames/certificate/doppler_certificate.json"))
    parser.add_argument("--output", type=Path,
                        default=script.with_name("point_obstruction.json"))
    args = parser.parse_args()
    raw = args.certificate.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    assert digest == EXPECTED_SHA256, "The proof is for the pinned witness only."
    data = json.loads(raw)
    assert data["scale"] == 30
    assert data["h_num"] == data["hs_num"] == 1
    assert data["h_den"] == data["hs_den"] == KNOT_DENOMINATOR
    assert data["kappas"] == [[j, 8] for j in range(-28, 29)]
    assert len(data["V"]) == 209 and len(data["mu"]) == 33
    assert len(data["W"]) == len(data["kappas"]) == 57
    assert all(len(values) == 209 for values in data["W"])
    compact_splines = [data["V"], *data["W"]]
    all_values = [x for values in compact_splines + [data["mu"]] for x in values]
    assert all(type(x) is int and 0 <= x < 2**53 for x in all_values)
    assert all(values[-1] == 0 for values in compact_splines)
    assert min(data["mu"]) > 0
    assert F(208, KNOT_DENOMINATOR) == F(13, 2)

    cost = sum((F((3*i+1)*values[i] + (3*i+2)*values[i+1], 3072*SCALE)
                for values in compact_splines
                for i in range(len(values)-1)), F(0))
    assert cost == EXPECTED_COST
    q = F(57, 56)
    s_squared = F(22185, 224**2)
    s = sqrt_interval(s_squared)
    assert q > 0 and 0 < s.lo < s.hi <= 1

    residual = spline_interval(data["V"], Interval.exact(q))
    for (numerator, denominator), values in zip(data["kappas"], data["W"]):
        if not any(values):
            continue
        kappa = F(numerator, denominator)
        a = sqrt_interval(kappa*kappa + s_squared)
        b = a + Interval.exact(kappa)
        b_prime = a - Interval.exact(kappa)
        assert a.lo > 0 and b.lo > 0 and b_prime.lo > 0
        two_q_a = Interval.exact(2*q) * a
        positive_branch = (
            g_interval(values, Interval.exact(q) + b)
            + g_interval(values, b - Interval.exact(q))
        ) / (two_q_a * b)
        negative_branch = g_interval(values, Interval.exact(q) - b_prime) / (
            two_q_a * b_prime)
        residual = residual + positive_branch + negative_branch

    residual = (residual
                + spline_interval(data["mu"], s, zero_after_last=False)
                * Interval.exact(q*q - s_squared)
                - Interval.exact(1))
    enclosure = strict_decimal_enclosure(residual)
    assert enclosure.hi < 0
    assert enclosure == Interval(F(-94523927983, 500000000000000),
                                 F(-37809571193, 200000000000000))
    # A global threshold rho must satisfy rho <= 1 + R(q,s) at this point.
    # Strict upper enclosure therefore gives a strict coefficient ceiling.
    coefficient_ceiling = 4*(1 + enclosure.hi)/cost
    assert coefficient_ceiling == F(13419235442628910645248,
                                    4375488100775146484375)
    deltas = [F(51, 262144), F(50, 262144), F(199, 1048576), F(198, 1048576)]
    checks = []
    for delta in deltas:
        margin = strict_decimal_enclosure(residual + Interval.exact(delta))
        checks.append({
            "delta": rational_record(delta),
            "R_plus_delta": interval_record(margin),
            "conclusion": ("globally infeasible: fails at this point"
                           if margin.hi < 0 else
                           "passes this point only; no global feasibility claim"),
        })
    assert (residual + Interval.exact(deltas[-1])).hi < 0
    mu_min = F(min(data["mu"]), SCALE)
    far_field = mu_min*(F(55, 32)**2 - 1) - 1
    assert far_field == F(17779750081, 549755813888) > 0

    receipt = {
        "status": "exact rational point obstruction passed",
        "scope": "Fixed October 2 witness only; not a continuum feasibility certificate.",
        "certificate_sha256": digest,
        "checker_sha256": hashlib.sha256(script.read_bytes()).hexdigest(),
        "arithmetic": "Fraction and integer isqrt only; decimals are diagnostic",
        "sqrt_bits": SQRT_BITS,
        "sqrt_rule": "n=isqrt(floor(x*2^(2b))); [n/2^b,(n+1)/2^b]; squares checked",
        "dimensions": {"compact_knots": 209, "kappas": 57, "mu_knots": 33,
                       "active_kappas": sum(any(v) for v in data["W"])},
        "cost": rational_record(cost),
        "q": rational_record(q),
        "s_squared": rational_record(s_squared),
        "residual": interval_record(enclosure),
        "strict_fixed_witness_coefficient_upper_bound": rational_record(coefficient_ceiling),
        "candidate_threshold_point_tests": checks,
        "exact_far_field_residual_lower_bound": rational_record(far_field),
        "limitations": [
            "A positive point margin does not certify the scalar inequality elsewhere.",
            "The coefficient ceiling concerns these fixed V,W,mu splines and their fixed cost.",
            "Changing the splines or constraint family is outside this obstruction.",
            "The analytic Doppler-to-eigenvalue implication is not proved by this script.",
        ],
    }
    args.output.write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps({"status": receipt["status"], "residual": receipt["residual"],
                      "coefficient_ceiling": rational_record(coefficient_ceiling)}, indent=2))


if __name__ == "__main__":
    main()
