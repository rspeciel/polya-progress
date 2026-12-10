#!/usr/bin/env python3
"""Certify a strict convolution-threshold gain over all scalar thresholds.

All decisions use Arb balls or exact Fraction arithmetic.  The finite
certificate is conditional on the analytic inertia and angular-tail
arguments in ../RESULT.md; it is not an eccentric eigenvalue calculation.
"""
import hashlib
import json
from fractions import Fraction
from pathlib import Path

from flint import arb, ctx

ctx.prec = 192
HERE = Path(__file__).resolve().parent


def ball(q):
    q = Fraction(q)
    return arb(q.numerator) / q.denominator


energy = Fraction(74, 5)
radius = Fraction(17, 25)
inner_energy = radius * radius * energy
k = ball(energy).sqrt()
mu = ball(inner_energy).sqrt()
outer = []
inner = []
for t, destination in [(k, outer), (mu, inner)]:
    for m in range(8):
        j = t.bessel_j(m)
        assert not j.contains(0)
        destination.append(t.bessel_y(m) / j)

# Strict rational enclosures used in the written outer-form proof.
outer_upper = [Fraction(-1, 10), Fraction(-66), Fraction(423, 1000),
               Fraction(-559, 1000), Fraction(-2)]
inner_lower = [Fraction(-459, 100), Fraction(4178, 10000),
               Fraction(-715, 1000)]
assert all(q < ball(u) for q, u in zip(outer, outer_upper))
assert all(q > ball(l) for q, l in zip(inner, inner_lower))

threshold_a = Fraction(49, 100)
threshold_b = Fraction(1, 4)
weights = [Fraction(1, 250), Fraction(1, 250), Fraction(1),
           Fraction(1, 4), Fraction(1, 25)]
row_budgets = [
    threshold_b * 2 * weights[1] / weights[0],
    threshold_b * (weights[0] + weights[2]) / weights[1],
    threshold_b * (weights[1] + weights[3]) / weights[2],
    threshold_b * (weights[2] + weights[4]) / weights[3],
    threshold_b * (weights[3] + weights[4]/4) / weights[4],
]
assert row_budgets[-1] == Fraction(13, 8)
assert threshold_b * (4 + Fraction(1, 4)) == Fraction(17, 16) < row_budgets[-1]
outer_margin = [threshold_a - u - budget
                for u, budget in zip(outer_upper, row_budgets)]
assert min(outer_margin) == Fraction(7, 2000)
assert all(m > 0 for m in outer_margin)

# v[-2]=-1/5, v[-1]=1, v[0]=-1/10, v[1]=1, v[2]=-1/5.
inner_quadratic_lower = (
    2 * (inner_lower[1] - threshold_a)
    + Fraction(1, 100) * (inner_lower[0] - threshold_a)
    + Fraction(2, 25) * (inner_lower[2] - threshold_a)
    + 4 * threshold_b * (Fraction(1, 10) + Fraction(1, 5))
)
assert inner_quadratic_lower == Fraction(21, 2500)
actual_inner_form = (
    2 * (inner[1] - ball(threshold_a))
    + ball(Fraction(1, 100)) * (inner[0] - ball(threshold_a))
    + ball(Fraction(2, 25)) * (inner[2] - ball(threshold_a))
    + ball(Fraction(3, 10))
)
assert actual_inner_form > ball(inner_quadratic_lower)


def symmetric_ldl_pivots(matrix):
    """Unpivoted exact-arithmetic identities, evaluated by enclosing Arb balls."""
    dimension = len(matrix)
    lower = [[arb(0) for _ in range(dimension)] for _ in range(dimension)]
    pivots = []
    for i in range(dimension):
        lower[i][i] = arb(1)
        pivot = matrix[i][i] - sum((lower[i][j]**2 * pivots[j]
                                    for j in range(i)), arb(0))
        assert not pivot.contains(0)
        pivots.append(pivot)
        for row in range(i+1, dimension):
            lower[row][i] = (matrix[row][i] - sum(
                (lower[row][j] * lower[i][j] * pivots[j]
                 for j in range(i)), arb(0))) / pivot
    return pivots


# A second harmonic recovers two negative boundary directions and hence the
# exact zero count here: C2=(7/3)I-2(U+U*)+(2/5)(U²+U*²).
second_a = Fraction(7, 3)
second_c1 = Fraction(-2)
second_c2 = Fraction(2, 5)
tail_lower = second_a + 381 - 2*(abs(second_c1)+abs(second_c2))
assert outer[7] < -381
assert tail_lower > 370
cross_hilbert_schmidt_squared = 2*(second_c1**2 + 2*second_c2**2)
assert cross_hilbert_schmidt_squared == Fraction(216, 25) < 9
outer_schur_safety = Fraction(9, 370)


def c_minus_q(ratios, cutoff, safety=Fraction(0)):
    indices = list(range(-cutoff, cutoff+1))
    result = []
    for m in indices:
        row = []
        for n in indices:
            if m == n:
                row.append(ball(second_a-safety)-ratios[abs(m)])
            elif abs(m-n) == 1:
                row.append(ball(second_c1))
            elif abs(m-n) == 2:
                row.append(ball(second_c2))
            else:
                row.append(arb(0))
        result.append(row)
    return result


outer_pivots = symmetric_ldl_pivots(c_minus_q(outer, 6, outer_schur_safety))
assert all(p > 0 for p in outer_pivots)
inner_c_minus_q = c_minus_q(inner, 3)
inner_q_minus_c = [[-entry for entry in row] for row in inner_c_minus_q]
inner_pivots = symmetric_ldl_pivots(inner_q_minus_c)
assert sum(p > 0 for p in inner_pivots) == 2
assert sum(p < 0 for p in inner_pivots) == 5

# Fresh verification that every scalar threshold has gain at most zero.
# Candidate ordering is chosen using midpoints, then checked by strict balls.
inner_order = sorted(range(6), key=lambda m: float(inner[m].mid()))
outer_order = sorted(range(6), key=lambda m: float(outer[m].mid()))
assert all(inner[a] < inner[b] for a, b in zip(inner_order, inner_order[1:]))
assert all(outer[a] < outer[b] for a, b in zip(outer_order, outer_order[1:]))
inner_sorted = [inner[m] for m in inner_order for _ in range(1 if m == 0 else 2)]
outer_sorted = [outer[m] for m in outer_order for _ in range(1 if m == 0 else 2)]
assert len(inner_sorted) == len(outer_sorted) == 11
assert all(i < o for i, o in zip(inner_sorted, outer_sorted))
assert energy < 16  # All orders m>=4 lie before their first J zero.

# Small root signs needed for D(k)=3 and D(mu)=1.  The analytic zero
# identification and spacing argument is written in the report.
root_sign_specs = [(0, Fraction(2404, 1000), 1),
                   (0, Fraction(2405, 1000), -1),
                   (1, Fraction(3831, 1000), 1),
                   (1, Fraction(3832, 1000), -1),
                   (2, Fraction(5), 1)]
root_signs = []
for order, x, sign in root_sign_specs:
    value = ball(x).bessel_j(order)
    assert sign * value > 0
    root_signs.append({"order": order, "x": str(x), "sign": sign,
                       "enclosure": str(value)})
assert Fraction(2405, 1000)**2 < inner_energy < Fraction(3831, 1000)**2
assert Fraction(3832, 1000)**2 < energy < 25

receipt = {
    "status": "certified finite arithmetic for strict convolution-threshold improvement",
    "precision_bits": ctx.prec,
    "energy": str(energy), "radius": str(radius),
    "inner_energy": str(inner_energy),
    "threshold_a": str(threshold_a), "threshold_b": str(threshold_b),
    "outer_ratios_orders_0_to_7": [str(x) for x in outer],
    "inner_ratios_orders_0_to_7": [str(x) for x in inner],
    "outer_upper_enclosures": [str(x) for x in outer_upper],
    "inner_lower_enclosures": [str(x) for x in inner_lower],
    "outer_row_margins": [str(x) for x in outer_margin],
    "outer_uniform_lower_bound_C_minus_Q": str(min(outer_margin)),
    "inner_positive_form_lower_bound": str(inner_quadratic_lower),
    "inner_positive_form_arb": str(actual_inner_form),
    "scalar_inner_order": inner_order, "scalar_outer_order": outer_order,
    "scalar_sorted_dominance_margins": [str(o-i) for i, o in zip(inner_sorted, outer_sorted)],
    "scalar_gain": 0, "convolution_gain_at_least": 1,
    "second_harmonic_threshold": {
        "a": str(second_a), "c1": str(second_c1), "c2": str(second_c2),
        "outer_cutoff": 6, "inner_trial_cutoff": 3,
        "tail_lower_bound": str(tail_lower),
        "cross_hilbert_schmidt_squared": str(cross_hilbert_schmidt_squared),
        "schur_safety": str(outer_schur_safety),
        "outer_ldl_pivots": [str(x) for x in outer_pivots],
        "inner_ldl_pivots": [str(x) for x in inner_pivots],
        "inner_positive_index_at_least": 2, "outer_positive_index": 0,
        "convolution_gain_at_least": 2, "eccentric_count_upper_bound": 0,
    },
    "outer_disk_count": 3, "inner_disk_count": 1,
    "eccentric_count_upper_bound": 1,
    "area_count_budget": str((1-radius*radius)*energy/4),
    "root_signs": root_signs,
    "analytic_dependencies": [
        "bounded convolution threshold inertia lemma with finite-support approximation",
        "adjacent-order Wronskian and j_(m,1)>m for the infinite outer tail",
        "strict sorted finite ratio dominance and monotonicity in frequency for scalar tail",
        "Bessel zero spacing and monotonicity for the two disk counts",
    ],
    "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
}
(HERE / "convolution_gain_certificate.json").write_text(json.dumps(receipt, indent=2) + "\n")
print("Certified: scalar gain 0; first harmonic gain at least 1; second harmonic gain at least 2.")
print("First harmonic margins:", min(outer_margin), inner_quadratic_lower,
      "; second harmonic positive LDL pivots:", len(outer_pivots),
      "; inner positive index:", sum(p > 0 for p in inner_pivots))
