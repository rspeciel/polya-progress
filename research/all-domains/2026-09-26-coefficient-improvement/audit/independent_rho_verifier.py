#!/usr/bin/env python3
"""Independent continuum verification with Python arbitrary-precision integers.

No original certificate code is imported or executed. This implementation reads
only JSON knot data. Coordinates have decimal denominator S, and each complete
dual term is rounded down once to denominator B. Spline and polynomial products
before that last rounding are exact, unlike the original fixed-point operations.
Adapted for an explicit rational rho on 26 September 2026 from the September
12 independent verifier. The mathematical enclosure is unchanged; this version
checks R >= rho-1 by cross multiplication and has explicit work/time limits.
See AUDIT.md for the analytic interface and verification boundary.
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
    parser.add_argument("--rho", required=True, help="Exact rational threshold, e.g. 999/1000")
    parser.add_argument("--max-inspected", type=int, default=10_000_000)
    parser.add_argument("--max-seconds", type=float, default=600.0)
    parser.add_argument("--progress-every", type=int, default=100_000)
    parser.add_argument("--enclosure", choices=("product", "endpoint"), default="product")
    parser.add_argument("--coordinate-scale", type=int, default=10**12)
    parser.add_argument("--bound-scale", type=int, default=10**18)
    args = parser.parse_args()
    data_bytes = args.data.read_bytes()
    require(hashlib.sha256(data_bytes).hexdigest()
            == "2da25c118cb750b9f1d13983af740526e1ad69ec0bb9ab935a2e0feba6201269",
            "Input must be the unchanged September 12 audited rational witness")
    data = json.loads(data_bytes)
    S, B = args.coordinate_scale, args.bound_scale
    D = data["data_denominator"]
    require(S >= 10**8 and S % 40 == 0, "Coordinate scale must be a multiple of 40 >= 10^8")
    require(B > 0, "Bound scale must be positive")
    require(0 < args.max_inspected and 0 < args.max_seconds, "Positive resource limits")
    require(args.progress_every > 0, "Positive progress interval")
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
    original_rho = Fraction(*data["rho"])
    require(original_rho == Fraction(499, 500), "Original data rho")
    rho = Fraction(args.rho)
    require(0 < rho <= 1, "This tail proof supports 0 < rho <= 1")
    # Integrate each affine segment directly in intercept/slope form.
    raw_cost = Fraction(0)
    for row in rows:
        for i, (left, right) in enumerate(zip(row, row[1:])):
            a, b = Fraction(i, 40), Fraction(i+1, 40)
            slope = Fraction(40*(right-left), D)
            intercept = Fraction(left, D)-slope*a
            raw_cost += intercept*(b*b-a*a) + Fraction(2, 3)*slope*(b**3-a**3)
    require(raw_cost == Fraction(855341549323, 644245094400), "Integrated raw cost")
    original_cost = raw_cost/original_rho
    require(original_cost == Fraction(data["cost_numerator"], data["cost_denominator"]), "Original recorded cost")
    require(original_cost == Fraction(4276707746615, 3214783021056), "Original effective cost")
    cost = raw_cost/rho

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
        if args.enclosure == "endpoint":
            # On a positive affine-spline segment, log(h) is concave.
            # Thus h is at least the lesser endpoint value. Zero endpoints
            # follow by continuity; zero extension beyond the support is exact.
            candidates = [lo, hi]
            first = 40*lo//S + 1
            stop = min((40*hi-1)//S + 1, len(row))
            candidates.extend(k*S//40 for k in range(first, stop))
            return min(x*(x*x+t)*spline_value_numerator(row, x) for x in candidates)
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
    stop_reason = None
    while pending:
        if inspected and inspected % args.progress_every == 0:
            print(f"Inspected {inspected}; accepted {accepted}; elapsed {time.monotonic()-start:.1f}s", flush=True)
        if inspected >= args.max_inspected:
            stop_reason = "inspection limit reached"
            break
        if inspected % 1000 == 0 and time.monotonic()-start >= args.max_seconds:
            stop_reason = "time limit reached"
            break
        q0, q1, s0, s1, depth = pending.pop()
        inspected += 1
        bound = lower_bound(q0, q1, s0, s1)
        # Exact comparison even when the threshold denominator does not divide B.
        if bound*rho.denominator >= (rho.numerator-rho.denominator)*B:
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
    complete = not pending
    if complete:
        require(inspected == 2*accepted-1, "Full binary subdivision tree accounting")
    else:
        require(stop_reason is not None, "Incomplete run has an explicit failure reason")
    result = {
        "status": f"PASS: exact continuum inequality R >= {rho-1}" if complete else "INCOMPLETE: no certificate",
        "complete": complete, "stop_reason": stop_reason, "pending_boxes": len(pending),
        "rho": str(rho), "residual_threshold": str(rho-1),
        "improves_original_rho": rho > original_rho,
        "max_inspected": args.max_inspected, "max_seconds": args.max_seconds,
        "enclosure": args.enclosure,
        "arithmetic": "Python arbitrary-precision integers; exact pre-rounding spline and polynomial products",
        "coordinate_scale": S, "bound_scale": B,
        "input_sha256": hashlib.sha256(data_bytes).hexdigest(),
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "inspected": inspected, "accepted": accepted, "max_depth": max_depth,
        "accepted_leaves_touching_q_zero": zero_q_leaves,
        "accepted_leaves_touching_s_zero": zero_s_leaves,
        "lowest_accepted_bound": str(Fraction(lowest_accepted, B)) if lowest_accepted is not None else None,
        "accepted_partition_sha256": partition_digest.hexdigest(),
        "raw_cost": str(raw_cost), "effective_cost": str(cost),
        "candidate_eigenvalue_coefficient_over_pi": str(4/cost),
        "certified_eigenvalue_coefficient_over_pi": str(4/cost) if complete else None,
        "elapsed_seconds": time.monotonic()-start,
        "boundary": "q,s positive within [0,2]x[0,1]; q>=2 follows from mu>=1/3 and nonnegative kernels",
        "proof_limit": "Computational scalar certificate; does not itself formalize the analytic spectral reduction or its checker in Lean",
    }
    output = json.dumps(result, indent=2)+"\n"
    print(output, end="", flush=True)
    if args.output:
        args.output.write_text(output)
    if not complete:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
