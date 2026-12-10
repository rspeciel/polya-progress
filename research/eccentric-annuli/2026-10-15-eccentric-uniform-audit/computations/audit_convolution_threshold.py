#!/usr/bin/env python3
"""Independent determinant-based audit of the convolution threshold example.

Recomputes all Bessel ratios at 256 bits and uses leading principal
determinants, rather than the producer's LDL recursion, for inertia.
The analytic infinite-tail argument is audited in the accompanying report.
"""
from fractions import Fraction
from pathlib import Path
import hashlib
import json

from flint import arb, arb_mat, ctx

ctx.prec = 256
HERE = Path(__file__).resolve().parent
PRODUCER = HERE.parents[1] / "2026-10-15-eccentric-translation-index" / "computations" / "convolution_gain_certificate.json"


def a(q):
    q = Fraction(q)
    return arb(q.numerator) / q.denominator


def ratios(energy):
    t = a(energy).sqrt()
    out = []
    for m in range(8):
        j = t.bessel_j(m)
        assert not j.contains(0)
        out.append(t.bessel_y(m) / j)
    return out


def matrix(q, cutoff, safety=0):
    indices = range(-cutoff, cutoff + 1)
    return [[a(Fraction(7, 3) - safety) - q[abs(m)] if m == n
             else a(-2) if abs(m - n) == 1
             else a(Fraction(2, 5)) if abs(m - n) == 2
             else arb(0) for n in indices] for m in indices]


def leading_determinants(mat):
    values = [arb(1)]
    signs = [1]
    for n in range(1, len(mat) + 1):
        det = arb_mat([row[:n] for row in mat[:n]]).det()
        assert not det.contains(0)
        values.append(det)
        signs.append(1 if det > 0 else -1)
    return values, signs


E = Fraction(74, 5)
r = Fraction(17, 25)
outer = ratios(E)
inner = ratios(r * r * E)
outer_det, outer_sign = leading_determinants(matrix(outer, 6, Fraction(9, 370)))
assert all(s == 1 for s in outer_sign)
inner_det, inner_sign = leading_determinants(matrix(inner, 3))
negative_pivots = sum(x != y for x, y in zip(inner_sign, inner_sign[1:]))
assert negative_pivots == 2

assert outer[7] < -381
tail_lower = Fraction(7, 3) + 381 - 2 * (2 + Fraction(2, 5))
cross_norm_squared = 2 * (4 + 2 * Fraction(4, 25))
assert tail_lower > 370
assert cross_norm_squared < 9

orders_in = sorted(range(6), key=lambda m: float(inner[m].mid()))
orders_out = sorted(range(6), key=lambda m: float(outer[m].mid()))
assert all(inner[x] < inner[y] for x, y in zip(orders_in, orders_in[1:]))
assert all(outer[x] < outer[y] for x, y in zip(orders_out, orders_out[1:]))
sorted_in = [inner[m] for m in orders_in for _ in range(1 if m == 0 else 2)]
sorted_out = [outer[m] for m in orders_out for _ in range(1 if m == 0 else 2)]
assert all(x < y for x, y in zip(sorted_in, sorted_out))

receipt = {
    "status": "passed",
    "precision_bits": ctx.prec,
    "method": "fresh Arb ratios and leading principal determinants; no producer LDL data used",
    "outer_energy": str(E), "radius": str(r),
    "outer_determinants": [str(x) for x in outer_det],
    "inner_determinants": [str(x) for x in inner_det],
    "inner_determinant_signs": inner_sign,
    "inner_positive_index_of_Q_minus_C_at_least": negative_pivots,
    "outer_Q_order_7": str(outer[7]),
    "tail_lower_bound": str(tail_lower),
    "cross_Hilbert_Schmidt_squared": str(cross_norm_squared),
    "sorted_scalar_dominance": True,
    "producer_receipt_sha256": hashlib.sha256(PRODUCER.read_bytes()).hexdigest(),
    "audit_script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    "limits": ["Analytic form-domain and Bessel-tail arguments are separate.",
               "Disk zero identification is not rerun by this script.",
               "This example is already covered by the elementary radial bound."]
}
(HERE / "convolution_threshold_audit.json").write_text(json.dumps(receipt, indent=2) + "\n")
print("PASS: outer form positive; inner form has two negative directions; scalar sorted dominance verified.")
