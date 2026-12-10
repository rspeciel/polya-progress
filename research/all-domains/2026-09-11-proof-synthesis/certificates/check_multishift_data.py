#!/usr/bin/env python3
"""Synthesis-created exact cross-check of JSON and embedded C++ spline data.

No third-party dependencies. Run from any directory with Python 3.
This checks data identity and exact costs; it does not replace the interval
certificate in polya_multishift_certificate.cpp.
"""
from fractions import Fraction
from pathlib import Path
import json
import re
import sys


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def array_body(text: str, name: str) -> str:
    match = re.search(r"const\s+(?:long long|int)\s+" + re.escape(name)
                      + r"(?:\[[^\]]+\])+\s*=\s*\{", text)
    if match is None:
        raise ValueError(f"Array not found: {name}")
    start = match.end()
    depth = 1
    for i in range(start, len(text)):
        if text[i] == "{":
            depth += 1
        elif text[i] == "}":
            depth -= 1
            if depth == 0:
                return text[start:i]
    raise ValueError(f"Unclosed array: {name}")


def integers(text: str) -> list[int]:
    return [int(x) for x in re.findall(r"-?\d+(?=LL\b|\s*[,}]|\s*$)", text)]


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    data = json.loads((root / "data/polya_multishift_data.json").read_text())
    source = (root / "certificates/polya_multishift_certificate.cpp").read_text()
    rows = [integers(row) for row in re.findall(r"\{([^{}]*)\}", array_body(source, "INPUT"))]
    mu = integers(array_body(source, "INPUT_MU"))
    shifts = integers(array_body(source, "SHIFT16"))
    scale_match = re.search(r"INPUT_SCALE\s*=\s*(\d+)LL", source)
    require(scale_match is not None, "Missing C++ input scale")
    scale = int(scale_match.group(1))
    require(data["n"] == 40, "Unexpected grid")
    require(scale == data["data_denominator"] == 2**30, "Scale mismatch")
    require(shifts == data["shifts_numerators_over_16"] == [0,4,9,16,25,36,49,64], "Shift mismatch")
    require(rows == data["values"], "JSON and C++ spline values differ")
    require(mu == data["mu"], "JSON and C++ multiplier values differ")
    # Reconstruct the ten sparse tables in the standalone synthesis appendix.
    # The synthesis TeX is part 1 of the run file next to this data folder.
    tex = (root.parent / "2026-09-11-proof-synthesis.tex").read_text().split("% ==== Part 2", 1)[0]
    appendix = tex.split(r"\appendix", 1)[1]
    tables = re.findall(r"\\begin\{longtable\}\{rrrrrr\}(.*?)\\end\{longtable\}",
                        appendix, re.S)
    require(len(tables) == 10, "Expected ten appendix data tables")
    for number, (table, expected_values) in enumerate(zip(tables, rows + [mu])):
        recovered = [0] * len(expected_values)
        seen = set()
        for line in table.splitlines():
            if not re.match(r"^\s*\d+\s*&", line):
                continue
            values = [int(x) for x in re.findall(r"\d+", line)]
            require(len(values) % 2 == 0, "Unpaired index/value in appendix")
            for index, value in zip(values[::2], values[1::2]):
                require(0 <= index < len(recovered) and index not in seen,
                        "Invalid or repeated appendix index")
                recovered[index] = value
                seen.add(index)
        require(recovered == expected_values, f"Appendix data table {number} differs")
    require(len(rows) == 9 and all(len(row) == 121 for row in rows), "Invalid spline dimensions")
    require(len(mu) == 41, "Invalid multiplier dimension")
    require(all(x >= 0 for row in rows for x in row), "Negative spline value")
    require(all(row[-1] == 0 for row in rows), "Nonzero outer spline endpoint")
    require(rows[0][0] == 2 * scale, "Expected V(0)=2")
    require(all(3*x >= scale for x in mu), "Multiplier below 1/3")
    numerator = sum((3*i+1)*row[i] + (3*i+2)*row[i+1]
                    for row in rows for i in range(120))
    c0 = Fraction(numerator, 3 * 40**2 * scale)
    rho = Fraction(*data["rho"])
    c = c0 / rho
    require(c0 == Fraction(855341549323,644245094400), "Unexpected C0")
    require(rho == Fraction(499,500), "Unexpected rho")
    require(c == Fraction(4276707746615,3214783021056), "Unexpected C")
    # JSON stores the effective counting cost C, rather than the raw cost C0.
    recorded = Fraction(data["cost_numerator"], data["cost_denominator"])
    require(recorded == c, "JSON effective cost does not match C")
    require(c < Fraction(4,3), "Cost is not below 4/3")
    require(4/c == Fraction(12859132084224,4276707746615), "Eigenvalue coefficient mismatch")
    print("EXACT DATA CONSISTENCY CHECK PASSED")
    print("All 9 x 121 spline knots, 41 multiplier knots, 8 shifts and scales agree.")
    print("All ten sparse data tables in the standalone LaTeX appendix also agree.")
    print(f"Raw integrated cost C0 = {c0}")
    print(f"rho = {rho}; effective counting cost C = {c} < 4/3")
    print(f"Eigenvalue coefficient divided by pi = {4/c} > 3")
    print(f"JSON recorded cost = {recorded}")
    print("Spline nonnegativity, zero outer endpoints, V(0)=2 and mu>=1/3 checked.")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, TypeError) as exc:
        print(f"FAILED: {exc}", file=sys.stderr)
        raise SystemExit(1)
