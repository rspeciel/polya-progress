#!/usr/bin/env python3
"""Replay Appendix A's ten Bessel enclosures using exact rational intervals.

Uses Python's standard library only. Run this file from any directory; it writes
check_bessel_input.json next to itself. Infinite-series identities and analytic
remainder bounds are explicit inputs, not proved by this finite computation.
"""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import factorial
from pathlib import Path
import platform


def point(x):
    x = F(x)
    return (x, x)


def add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def neg(a):
    return (-a[1], -a[0])


def sub(a, b):
    return add(a, neg(b))


def mul(a, b):
    ends = [x * y for x in a for y in b]
    return (min(ends), max(ends))


def div(a, b):
    assert b[0] > 0 or b[1] < 0, "Denominator enclosure meets zero"
    return mul(a, (1 / b[1], 1 / b[0]))


def scale(c, a):
    return mul(point(c), a)


def around(center, error):
    assert error >= 0
    return (center - error, center + error)


def log_interval(y):
    y = F(y)
    assert y > 0
    z = (y - 1) / (y + 1)
    center = 2 * sum((z ** (2 * p + 1) / (2 * p + 1)
                      for p in range(80)), F(0))
    error = 2 * abs(z) ** 161 / (161 * (1 - z * z))
    return around(center, error)


def atan_interval(x):
    x = F(x)
    assert 0 < x < 1
    center = sum(((-1) ** p * x ** (2 * p + 1) / (2 * p + 1)
                  for p in range(40)), F(0))
    return around(center, x ** 81 / 81)


PI = sub(scale(16, atan_interval(F(1, 5))),
         scale(4, atan_interval(F(1, 239))))
H = [F(0)]
for index in range(1, 65):
    H.append(H[-1] + F(1, index))
gamma_base = add(sub(point(H[64]), scale(6, log_interval(2))),
                 point(-F(1, 128) + F(1, 12 * 64 ** 2)
                       - F(1, 120 * 64 ** 4)))
GAMMA = (gamma_base[0], gamma_base[1] + F(1, 252 * 64 ** 6))


def term(n, p, x):
    return (x / 2) ** (n + 2 * p) / (factorial(p) * factorial(n + p))


def bessel_j(n, x):
    x = F(x)
    assert 0 <= n <= 3 and 0 < x <= 5
    center = sum(((-1) ** p * term(n, p, x)
                  for p in range(40)), F(0))
    return around(center, term(n, 40, x))


def bessel_y(n, x):
    x = F(x)
    j = bessel_j(n, x)
    finite = sum((F(factorial(n - p - 1), factorial(p))
                  * (x / 2) ** (2 * p - n) for p in range(n)), F(0))
    center = sum(((-1) ** p * (H[p] + H[n + p]) * term(n, p, x)
                  for p in range(40)), F(0))
    error = (H[40] + H[n + 40]) * term(n, 40, x)
    pi_y = sub(sub(scale(2, mul(add(log_interval(x / 2), GAMMA), j)),
                   point(finite)), around(center, error))
    return div(pi_y, PI)


def quotient(n, x):
    return div(bessel_y(n, x), bessel_j(n, x))


def rational_decimal_bounds(interval, digits=20):
    """Display an enclosing rational interval; all decisions use full fractions."""
    unit = 10 ** digits
    low = interval[0] * unit
    high = interval[1] * unit
    lower = low.numerator // low.denominator
    upper = -((-high.numerator) // high.denominator)

    def decimal(integer):
        sign = "-" if integer < 0 else ""
        integer = abs(integer)
        return f"{sign}{integer // unit}.{integer % unit:0{digits}d}"

    return [decimal(lower), decimal(upper)]


TABLE = [
    ("J", 0, "2.404", "0.0004286", "0.0004287"),
    ("J", 0, "2.405", "-0.0000906", "-0.0000905"),
    ("J", 1, "3.831", "0.0002843", "0.0002844"),
    ("J", 1, "3.832", "-0.0001185", "-0.0001184"),
    ("J", 2, "5", "0.0465651", "0.0465652"),
    ("q", 0, "1.63", "0.9824", "0.9825"),
    ("q", 0, "4.22", "0.2704", "0.2705"),
    ("q", 1, "4.22", "-2.5044", "-2.5043"),
    ("q", 2, "4.22", "0.8981", "0.8982"),
    ("Y", 3, "4.22", "-0.1049", "-0.1048"),
]


def main():
    rows = []
    functions = {"J": bessel_j, "Y": bessel_y, "q": quotient}
    for kind, order, x, low, high in TABLE:
        actual = functions[kind](order, F(x))
        assert F(low) < actual[0] <= actual[1] < F(high), (
            kind, order, x, rational_decimal_bounds(actual))
        row = {
            "kind": kind, "order": order, "x": str(F(x)),
            "source_strict_enclosure": [low, high],
            "computed_rational_enclosure_rounded_outwards":
                rational_decimal_bounds(actual),
            "passed": True,
        }
        if kind == "q":
            row["denominator_enclosure_rounded_outwards"] = (
                rational_decimal_bounds(bessel_j(order, F(x))))
        rows.append(row)

    # Finite arithmetic supporting the source's analytic zero identification
    # and its rank-three parameter box. No new zero-count theorem is inferred.
    checks = {
        "pi_lower_exceeds_3.14": PI[0] > F("3.14"),
        "J1_two_term_lower_bound_positive_to_2.405":
            1 - F("2.405") ** 2 / 8 > 0,
        "one_plus_pi_exceeds_3.832": 1 + PI[0] > F("3.832"),
        "two_plus_pi_exceeds_5": 2 + PI[0] > 5,
        "J0_second_zero_spacing_arithmetic":
            16 * PI[0] ** 2 > 17 * (5 - F("2.404")) ** 2,
        "radial_bound_at_two_thirds_exceeds_12":
            F(5, 4) * PI[0] ** 2 - F(5, 16) > 12,
        "inner_box_lower_bound":
            F("3.831") ** 2 - 12 > F("1.63") ** 2,
        "outer_box_upper_bound":
            12 + F("2.405") ** 2 < F("4.22") ** 2,
        "reduced_frequency_below_5": F(108, 5) < 25,
    }
    assert all(checks.values()), checks
    script = Path(__file__).resolve()
    source = script.parent.parent.parent / "2026-10-15-eccentric-phase-comparison.tex"
    receipt = {
        "status": "passed",
        "scope": "Exact rational replay of the ten Appendix A table rows and stated auxiliary arithmetic only",
        "arithmetic": "Python standard-library fractions.Fraction; no floating-point arithmetic in any decision",
        "python_version": platform.python_version(),
        "source_sha256": sha256(source.read_bytes()).hexdigest(),
        "checker_sha256": sha256(script.read_bytes()).hexdigest(),
        "parameters": {
            "bessel_sum_indices": [0, 39], "bessel_first_omitted_index": 40,
            "log_sum_indices": [0, 79], "log_first_omitted_power": 161,
            "atan_sum_indices": [0, 39], "atan_first_omitted_power": 81,
            "gamma_harmonic_index": 64,
            "gamma_remainder_upper": str(F(1, 252 * 64 ** 6)),
            "display_decimal_places": 20,
        },
        "pi_enclosure_rounded_outwards": rational_decimal_bounds(PI),
        "gamma_enclosure_rounded_outwards": rational_decimal_bounds(GAMMA),
        "table_rows": rows,
        "auxiliary_exact_checks": checks,
        "analytic_inputs_not_certified_by_this_program": [
            "Integer-order J and Y Bessel series and their decreasing-alternating-tail bounds as derived in Appendix A",
            "Logarithm and arctangent series identities and remainder bounds; Machin's identity",
            "Signed positive-real digamma remainder giving the Euler constant interval",
            "Bessel ODE, simple zeros, zero-spacing argument, first-zero order bound, and interlacing/order monotonicity",
            "Interface identity, Green-kernel expansion, unitary translation, finite-support form-domain argument and count endpoints",
            "Radial variational inequality and the analytic assembly of the rank-three theorem",
        ],
        "not_performed": [
            "Eccentric-domain eigensolve", "Higher-rank common-phase certificate",
            "Replay of prior large radius/rank certificates", "Full independent proof audit",
        ],
    }
    output = script.with_suffix(".json")
    output.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(f"PASS: {len(rows)} exact-rational table enclosures and {len(checks)} auxiliary checks")
    print(f"Receipt: {output}")


if __name__ == "__main__":
    main()
