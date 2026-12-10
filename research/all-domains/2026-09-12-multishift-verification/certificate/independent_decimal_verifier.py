#!/usr/bin/env python3
"""Independent continuum verification with Python arbitrary-precision integers.

No original certificate code is imported or executed. This implementation reads
only JSON knot data. Coordinates have decimal denominator S, and each complete
dual term is rounded down once to denominator B. Spline and polynomial products
before that last rounding are exact, unlike the original fixed-point operations.
See AUDIT.md for the enclosure proof and verification boundary.
"""
from __future__ import annotations

import argparse
from fractions import Fraction
from functools import lru_cache
import hashlib
import json
from math import isqrt
from pathlib import Path
import struct
import time


def require(test: bool, explanation: str) -> None:
    if not test:
        raise ValueError(explanation)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parents[2]
                        / "2026-09-11-proof-synthesis/data/polya_multishift_data.json")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--coordinate-scale", type=int, default=10**12)
    parser.add_argument("--bound-scale", type=int, default=10**18)
    args = parser.parse_args()
    data_bytes = args.data.read_bytes()
    data = json.loads(data_bytes)
    S, B = args.coordinate_scale, args.bound_scale
    D = data["data_denominator"]
    require(S >= 10**8 and S % 40 == 0, "Coordinate scale must be a multiple of 40 >= 10^8")
    require(B > 0 and B % 500 == 0, "Bound scale must be positive and divisible by 500")
    require(data["n"] == 40 and D == 2**30, "Unexpected knot normalization")
    rows = tuple(tuple(row) for row in data["values"])
    mu = tuple(data["mu"])
    require(len(rows) == 9 and all(len(row) == 121 for row in rows), "Spline dimensions")
    require(len(mu) == 41, "Multiplier dimensions")
    require(all(isinstance(v, int) and v >= 0 for row in rows for v in row), "Spline nonnegativity")
    require(all(row[-1] == 0 for row in rows), "Outer endpoint must be zero")
    require(all(isinstance(v, int) and 3*v >= D for v in mu), "Multiplier lower bound")
    require(rows[0][0] == 2*D, "Positive V at zero")
    shifts = data["shifts_numerators_over_16"]
    require(shifts == [0, 4, 9, 16, 25, 36, 49, 64], "Shift set")
    tauS2 = tuple(t*S*S//16 for t in shifts)
    rho = Fraction(*data["rho"])
    require(rho == Fraction(499, 500), "Target rho")
    # Integrate each affine segment directly in intercept/slope form.
    raw_cost = Fraction(0)
    for row in rows:
        for i, (left, right) in enumerate(zip(row, row[1:])):
            a, b = Fraction(i, 40), Fraction(i+1, 40)
            slope = Fraction(40*(right-left), D)
            intercept = Fraction(left, D)-slope*a
            raw_cost += intercept*(b*b-a*a) + Fraction(2, 3)*slope*(b**3-a**3)
    require(raw_cost == Fraction(855341549323, 644245094400), "Integrated raw cost")
    cost = raw_cost/rho
    require(cost == Fraction(data["cost_numerator"], data["cost_denominator"]), "Recorded cost")
    require(cost == Fraction(4276707746615, 3214783021056) and cost < Fraction(4, 3), "Final cost")

    def spline_value_numerator(row: tuple[int, ...], x: int) -> int:
        """Exact spline value at x/S, with common denominator D*S."""
        require(x >= 0, "Nonnegative radius")
        index, residue = divmod(40*x, S)
        if index >= len(row)-1:
            return row[-1]*S
        return row[index]*S + (row[index+1]-row[index])*residue

    def spline_range(row: tuple[int, ...], lo: int, hi: int) -> tuple[int, int]:
        """Exact extrema numerators: two endpoints and every interior knot."""
        require(0 <= lo <= hi, "Ordered radius interval")
        left = spline_value_numerator(row, lo)
        right = spline_value_numerator(row, hi)
        minimum, maximum = min(left, right), max(left, right)
        # Strictly interior knots suffice, since the endpoints are already used.
        first = 40*lo//S + 1
        stop = min((40*hi-1)//S + 1, len(row))
        for k in range(first, stop):
            value = row[k]*S
            minimum = min(minimum, value)
            maximum = max(maximum, value)
        return minimum, maximum

    @lru_cache(maxsize=65536)
    def ordinary_range(lo: int, hi: int) -> int:
        return spline_range(rows[0], lo, hi)[0]

    @lru_cache(maxsize=65536)
    def multiplier_range(lo: int, hi: int) -> tuple[int, int]:
        return spline_range(mu, lo, hi)

    @lru_cache(maxsize=65536)
    def roots(lo: int, hi: int) -> tuple[tuple[int, int], ...]:
        result = []
        for t in tauS2:
            lower = isqrt(lo*lo+t)
            radicand = hi*hi+t
            upper_floor = isqrt(radicand)
            upper = upper_floor + (upper_floor*upper_floor != radicand)
            require(lower*lower <= lo*lo+t < (lower+1)*(lower+1), "Lower root enclosure")
            require((upper-1)*(upper-1) < radicand <= upper*upper or upper == 0,
                    "Upper root enclosure")
            result.append((lower, upper))
        return tuple(result)

    def polynomial_product_lower(row: tuple[int, ...], t: int, lo: int, hi: int) -> int:
        """Numerator of h lower bound, with denominator D*S^4."""
        minimum = spline_range(row, lo, hi)[0]
        return lo*(lo*lo+t)*minimum

    def lower_bound(q0: int, q1: int, s0: int, s1: int) -> int:
        """Returns a certified lower bound numerator for R, denominator B."""
        value = ordinary_range(q0, q1)*B//(D*S)-B
        diff = q0*q0-s1*s1
        mlo, mhi = multiplier_range(s0, s1)
        chosen_mu = mlo if diff >= 0 else mhi
        value += chosen_mu*diff*B//(D*S**3)
        for row, t, (a0, a1) in zip(rows[1:], tauS2, roots(s0, s1)):
            plus_lo, plus_hi = q0+a0, q1+a1
            left, right = q0-a1, q1-a0
            abs_lo = max(0, left, -right)
            abs_hi = max(abs(left), abs(right))
            h = (polynomial_product_lower(row, t, plus_lo, plus_hi)
                 + polynomial_product_lower(row, t, abs_lo, abs_hi))
            denominator = 2*q1*(s1*s1+t)*D*S
            require(denominator > 0 and h >= 0, "Positive kernel denominator and numerator")
            value += h*B//denominator
        return value

    start = time.monotonic()
    pending = [(0, 2*S, 0, S, 0)]
    inspected = accepted = max_depth = zero_q_leaves = zero_s_leaves = 0
    lowest_accepted = None
    partition_digest = hashlib.sha256()
    while pending:
        q0, q1, s0, s1, depth = pending.pop()
        inspected += 1
        bound = lower_bound(q0, q1, s0, s1)
        if bound >= -B//500:
            accepted += 1
            max_depth = max(max_depth, depth)
            zero_q_leaves += q0 == 0
            zero_s_leaves += s0 == 0
            lowest_accepted = bound if lowest_accepted is None else min(lowest_accepted, bound)
            partition_digest.update(struct.pack(">QQQQ", q0, q1, s0, s1))
            continue
        # Ties split s, unlike the original C++ subdivision order.
        if q1-q0 > s1-s0:
            midpoint = (q0+q1)//2
            require(q0 < midpoint < q1, "Cannot refine q interval")
            pending.extend([(midpoint, q1, s0, s1, depth+1), (q0, midpoint, s0, s1, depth+1)])
        else:
            midpoint = (s0+s1)//2
            require(s0 < midpoint < s1, "Cannot refine s interval")
            pending.extend([(q0, q1, midpoint, s1, depth+1), (q0, q1, s0, midpoint, depth+1)])
        if inspected % 100000 == 0:
            print(f"Inspected {inspected}; accepted {accepted}; elapsed {time.monotonic()-start:.1f}s", flush=True)
        require(inspected <= 10_000_000, "Resource limit exceeded; certificate incomplete")
    require(inspected == 2*accepted-1, "Full binary subdivision tree accounting")
    result = {
        "status": "PASS: exact continuum inequality R >= -1/500",
        "arithmetic": "Python arbitrary-precision integers; exact pre-rounding spline and polynomial products",
        "coordinate_scale": S, "bound_scale": B,
        "input_sha256": hashlib.sha256(data_bytes).hexdigest(),
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "inspected": inspected, "accepted": accepted, "max_depth": max_depth,
        "accepted_leaves_touching_q_zero": zero_q_leaves,
        "accepted_leaves_touching_s_zero": zero_s_leaves,
        "lowest_accepted_bound": str(Fraction(lowest_accepted, B)),
        "accepted_partition_sha256": partition_digest.hexdigest(),
        "raw_cost": str(raw_cost), "effective_cost": str(cost),
        "eigenvalue_coefficient_over_pi": str(4/cost),
        "elapsed_seconds": time.monotonic()-start,
        "boundary": "q,s positive within [0,2]x[0,1]; q>=2 follows from mu>=1/3 and nonnegative kernels",
        "proof_limit": "Computational scalar certificate; does not itself formalize the analytic spectral reduction or its checker in Lean",
    }
    output = json.dumps(result, indent=2)+"\n"
    print(output, end="", flush=True)
    if args.output:
        args.output.write_text(output)


if __name__ == "__main__":
    main()
