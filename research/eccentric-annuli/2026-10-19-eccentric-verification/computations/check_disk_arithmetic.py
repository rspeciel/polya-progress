#!/usr/bin/env python3
"""Diagnostic cross-check of independent native disk-bracket algorithms.

This is additional ABI/portability checking, not the continuum certificate.
Run while run_certificates.py's temporary native libraries are available.
"""
import ctypes as C
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import time

BASE = Path(__file__).resolve().parents[1] / "disk-compact"
direct = C.CDLL(str(BASE / "certification_disk.so"))
poly = C.CDLL(str(BASE / "certification_disk_poly.so"))
functions = {}
for library, names in ((direct, ("disk_bracket", "disk_bracket_fast", "disk_bracket_sharp")),
                       (poly, ("disk_bracket_poly", "disk_bracket_poly_coarse"))):
    for name in names:
        fn = getattr(library, name)
        fn.argtypes = (C.c_double, C.POINTER(C.c_long), C.POINTER(C.c_long))
        fn.restype = C.c_int
        functions[name] = fn

arguments = [Fraction(x) for x in (1, 2, 3, 10, 20, 100, 200, 330, 500, 1000, 1728, 5000, 65536)]
arguments += [Fraction(1, 128), Fraction(9, 8), Fraction(27445, 128),
              Fraction(35001, 4), Fraction(20183, 4)]
arguments += [Fraction(n) + Fraction(s, 2**20) for n in (3, 20, 200, 500, 1000) for s in (-1, 1)]
rows = []
started = time.monotonic()
for value in arguments:
    t = float(value)
    assert Fraction(t) == value
    brackets = {}
    for name, fn in functions.items():
        lo, hi = C.c_long(), C.c_long()
        assert fn(t, C.byref(lo), C.byref(hi)) == 0
        assert 0 <= lo.value <= hi.value
        brackets[name] = [lo.value, hi.value]
    assert max(v[0] for v in brackets.values()) <= min(v[1] for v in brackets.values())
    rows.append({"argument": str(value), "brackets": brackets})
print("PASS", len(rows), "arguments; five separately evaluated bracket algorithms", flush=True)
result = {"status": "pass", "scope": "Diagnostic cross-check; full proof uses continuum covers and analytic code audit",
          "seconds": time.monotonic()-started, "rows": rows,
          "checker_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
(BASE / "native_disk_crosscheck.json").write_text(json.dumps(result, indent=2) + "\n")
