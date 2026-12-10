#!/usr/bin/env python3
"""Exact audit of the repaired gradient witness and its recorded coverage.

Run: python3 -B repair_exact_checks.py

The only output written is repair_exact_checks.json beside this script.
Python Fraction/isqrt arithmetic proves the point obstruction, exact costs,
far-field bound, input restrictions, and monotonicity of the repair.  This
script also checks all source/input/receipt hashes and reconstructs the union
of COMPLETED interval covers.  It does not rerun the C++ interval verifier,
formalize its arithmetic, or mechanically prove the analytic Bessel theorem.
The completed recorded C++ runs retain their stated IEEE arithmetic and
compiler assumptions.  No part of the failed base run is used as a cover.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction as F
import hashlib
import json
from pathlib import Path
import re

from point_obstruction import (
    Interval, SQRT_BITS, g_interval, interval_record, rational_record,
    spline_at, sqrt_interval, strict_decimal_enclosure,
)


HERE = Path(__file__).resolve().parent
BASE_SHA = "66ec85e70236dd8772d198fbdc1a65de639ced7de7a3d76dfb8b64096a200b30"
REPAIRED_SHA = "81810292935609f986b41cc02d2f5597a502da1075a59dff55a095f8e0f406a9"
VERIFIER_SHA = "e2e24fabf1f39c3c0a82a84b317bdece82719f22610092a282a4edce33073a0d"
OLD_SHA = "d393ca93a9dfb37786d0386edc7a6896309f2dd901606d91bdd85a220313b2a7"
SCALE = 2**30
DELTA = F(1, 8192)
RHO = 1 - DELTA
QB = F(55, 32)
FLAGS = ["-O2", "-std=c++17", "-frounding-math", "-fno-fast-math",
         "-ffp-contract=off"]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_json(name):
    return json.loads((HERE / name).read_text())


def validate_data(data):
    assert set(data) == {"scale", "h_num", "h_den", "hs_num", "hs_den",
                         "kappas", "V", "G", "W", "mu"}
    assert (data["scale"], data["h_num"], data["h_den"],
            data["hs_num"], data["hs_den"]) == (30, 1, 32, 1, 32)
    assert data["kappas"] == [[j, 8] for j in range(-28, 29)]
    assert len(data["W"]) == len(data["kappas"]) == 57
    assert len(data["mu"]) == 33
    compact = [data["V"], data["G"], *data["W"]]
    assert all(len(v) == 209 and v[-1] == 0 for v in compact)
    numbers = [n for v in [*compact, data["mu"]] for n in v]
    assert all(type(n) is int and 0 <= n < 2**52 for n in numbers)
    assert min(data["mu"]) > 0
    assert sum(any(v) for v in data["W"]) == 33
    assert data["V"][0] > 0
    for numerator, denominator in data["kappas"]:
        assert type(numerator) is int and type(denominator) is int
        assert 0 < denominator <= 256 and denominator & (denominator-1) == 0
        assert abs(numerator) <= 16 * denominator
        # These restrictions put each dyadic kappa square within 25 bits.
        assert abs(numerator) <= 4096 and numerator*numerator < 2**25
    for number in [DELTA, QB]:
        assert number.denominator & (number.denominator-1) == 0
        assert 0 < number.numerator < 2**52 and number.denominator < 2**52
    assert 0 < DELTA < 1 and QB*32 == 55 and 1 <= QB <= 64
    return max(numbers)


def spline_cost(values):
    # Exact integral of 2q times the linear interpolant on each [i/32,(i+1)/32].
    return sum((F((3*i+1)*values[i] + (3*i+2)*values[i+1], 3072*SCALE)
                for i in range(len(values)-1)), F())


def costs(data):
    cv = spline_cost(data["V"])
    cg = spline_cost(data["G"])
    cw = sum(map(spline_cost, data["W"]), F())
    return cv, cg, cw, cv+cg+cw


def converted_input_sha(data):
    # Reconstruct the complete temporary verifier input, including whitespace.
    lines = [f"{len(data['V'])} {len(data['W'])} {len(data['mu'])}"]
    lines.extend(" ".join(map(str, v)) for v in [data["V"], data["G"]])
    for (n, d), values in zip(data["kappas"], data["W"]):
        lines.append(f"{n} {d} " + " ".join(map(str, values)))
    lines.append(" ".join(map(str, data["mu"])))
    return hashlib.sha256(("\n".join(lines) + "\n").encode()).hexdigest()


def residual_at(data, q, s):
    """Exact rational interval for the ENTIRE residual, including G.

    Only sqrt(kappa^2+s^2) needs enclosure.  Each enclosure uses integer
    isqrt and explicit rational square comparisons in sqrt_interval.  The
    zero extensions in g_interval include both indicator transitions.
    """
    assert isinstance(q, F) and isinstance(s, F) and q > 0 and 0 < s <= 1
    s2 = s*s
    value = Interval.exact(
        spline_at(data["V"], q, True)
        + (q*q/s2)*spline_at(data["G"], q, True)
        + spline_at(data["mu"], s, False)*(q*q-s2) - 1
    )
    for (numerator, denominator), weight in zip(data["kappas"], data["W"]):
        if not any(weight):
            continue
        kappa = F(numerator, denominator)
        a = sqrt_interval(kappa*kappa+s2)
        b = a + Interval.exact(kappa)
        bp = a - Interval.exact(kappa)
        assert a.lo > 0 and b.lo > 0 and bp.lo > 0
        iq = Interval.exact(q)
        denominator1 = Interval.exact(2*q)*a*b
        denominator2 = Interval.exact(2*q)*a*bp
        value = (value
                 + (g_interval(weight, iq+b) + g_interval(weight, b-iq))
                 / denominator1
                 + g_interval(weight, iq-bp)/denominator2)
    return value


def check_completed_receipt(run, first, last, certificate_sha, repaired=False):
    """Accept only an entire successful run, with exact arguments/coverage."""
    assert run["success"] is True
    path = HERE / run["receipt"]
    assert path.parent == HERE and sha(path) == run["sha256"]
    contents = path.read_text()
    prefix = "Repaired certificate" if repaired else "Certificate"
    assert contents.startswith(f"{prefix} SHA256: {certificate_sha}\n")
    if not repaired:
        assert f"Verifier SHA256: {VERIFIER_SHA}\n" in contents
    assert len(re.findall(r"^Arguments:", contents, re.M)) == 1
    assert f"Arguments: 1 8192 55 32 {first} {last}\n" in contents
    assert len(re.findall(r"^Exit code: 0$", contents, re.M)) == 1
    assert "UNRESOLVED" not in contents and "INVALID" not in contents
    assert "format=gradient-v1 knots=209 kappas=57 active=33 G_nonzero=1 " in contents
    settings = re.findall(
        r"^delta=1/8192 qbig=55/32 total_columns=55 "
        r"requested_columns=\[(\d+),(\d+)\] far_lower=([^\n]+)$", contents, re.M)
    assert len(settings) == 1 and tuple(map(int, settings[0][:2])) == (first, last)
    assert F(settings[0][2]) > 0
    completed = re.findall(
        r"^VERIFIED delta=1/8192 q_columns=\[(\d+),(\d+)\]/32 "
        r"s_range=\(0,1\] boxes=(\d+) leaves=(\d+) max_depth=(\d+) "
        r"min_leaf_lower=([^ ]+) full_compact_coverage=(\d+)$", contents, re.M)
    assert len(completed) == 1
    a, b, boxes, leaves, depth, lower, full = completed[0]
    a, b, boxes, leaves, depth, full = map(int, (a, b, boxes, leaves, depth, full))
    assert (a, b) == (first, last) and 0 <= a <= b < 55
    assert full == int(first == 0 and last == 54)
    assert 0 <= depth <= 70 and leaves > 0
    assert boxes == 2*leaves - 32*(last-first+1)
    # The logged 17-digit decimal is checked too.  The exact dyadic threshold
    # itself is -1/8192; no rounded decimal acceptance threshold is introduced.
    assert F(lower) >= -DELTA
    histograms = re.findall(r"^depth_histogram:(.*)$", contents, re.M)
    assert len(histograms) == 1
    histogram = [tuple(map(int, term.split(":"))) for term in histograms[0].split()]
    assert len({d for d, count in histogram}) == len(histogram)
    assert all(0 <= d <= depth and count > 0 for d, count in histogram)
    assert max(d for d, count in histogram) == depth
    assert sum(count for d, count in histogram) == leaves
    # Each bisection halves one box's area.  This is an independent exact
    # accounting check on all terminal boxes, additional to the tree identity.
    assert sum((F(count, 2**d) for d, count in histogram), F()) == 32*(last-first+1)
    return {"receipt": path.name, "sha256": sha(path), "columns": [first, last],
            "certificate_sha256": certificate_sha, "boxes": boxes, "leaves": leaves,
            "max_depth": depth, "proof_role": (
                "fresh complete cover of repaired data" if repaired
                else "complete base cover inherited by pointwise V domination")}


def main():
    base_path = HERE / "gradient_candidate.json"
    repaired_path = HERE / "gradient_repaired.json"
    base_manifest_path = HERE / "gradient_verification.json"
    repair_manifest_path = HERE / "gradient_repair_verification.json"
    assert sha(base_path) == BASE_SHA and sha(repaired_path) == REPAIRED_SHA
    assert sha(HERE / "verify_gradient.cpp") == VERIFIER_SHA
    base, repaired = read_json(base_path.name), read_json(repaired_path.name)
    original, repair = read_json(base_manifest_path.name), read_json(repair_manifest_path.name)
    maximum = max(validate_data(base), validate_data(repaired))
    assert original["status"] == "unresolved: not a certified witness"
    assert repair["status"] == "complete continuum proof by monotone repair"
    assert original["certificate_sha256"] == repair["base_sha256"] == BASE_SHA
    assert repair["repaired_sha256"] == REPAIRED_SHA
    assert original["verifier_sha256"] == repair["verifier_sha256"] == VERIFIER_SHA
    assert original["driver_sha256"] == sha(HERE / "verify_new.py")
    assert repair["driver_sha256"] == sha(HERE / "repair_gradient.py")
    assert repair["base_verification_sha256"] == sha(base_manifest_path)
    assert original["flags"] == repair["flags"] == FLAGS
    assert original["compiler"] == repair["compiler"]
    assert converted_input_sha(base) == original["converted_input_sha256"]
    assert converted_input_sha(repaired) == repair["converted_input_sha256"]
    assert F(original["delta"]) == DELTA
    assert F(original["rho"]) == F(repair["rho"]) == RHO

    assert all(base[key] == repaired[key] for key in base if key != "V")
    differences = [b-a for a, b in zip(base["V"], repaired["V"])]
    assert differences == [2**15 if i in (26, 27) else 0 for i in range(209)]
    assert all(n >= 0 for n in differences)
    assert repair["patch"] == "Add 2^15 to V numerator knots 26 and 27; change nothing else."
    # Nonnegative nodal differences imply pointwise domination on every
    # segment by the nonnegative linear interpolation coefficients.
    cost_base = costs(base)
    cost_repaired = costs(repaired)
    assert cost_base == (F(378176208475, 3298534883328), F(6040177, 274877906944),
                         F(653834081475, 549755813888), F(4301253179449, 3298534883328))
    assert cost_repaired == (F(378186628699, 3298534883328), F(6040177, 274877906944),
                             F(653834081475, 549755813888), F(4301263599673, 3298534883328))
    assert tuple(map(F, [original[k] for k in ("V_cost", "G_cost", "W_cost", "cost")])) == cost_base
    assert F(repair["cost"]) == cost_repaired[-1]
    cost_increase = cost_repaired[-1]-cost_base[-1]
    assert cost_increase == spline_cost(differences) == F(53, 16777216)
    assert F(repair["cost_increase"]) == cost_increase
    coefficient = 4*RHO/cost_repaired[-1]
    assert coefficient == F(repair["coefficient"]) == F(13192528920576, 4301263599673)
    assert F(original["coefficient"]) == 4*RHO/cost_base[-1]
    old_coefficient = F(2198486384640, 716879970431)
    tightened_coefficient = F(2198595436544, 716879970431)
    assert coefficient > tightened_coefficient > old_coefficient
    old_path = HERE.parents[1] / "2026-10-02-doppler-frames/certificate/doppler_certificate.json"
    assert sha(old_path) == OLD_SHA
    old = json.loads(old_path.read_text())
    assert old["W"] == repaired["W"] and old["kappas"] == repaired["kappas"]
    v0 = F(repaired["V"][0], SCALE)
    assert v0 == F(960763945, 1073741824) > 0
    first_segment_lower = F(min(repaired["V"][:2]), SCALE)
    assert first_segment_lower > 0
    mu_min = F(min(repaired["mu"]), SCALE)
    far = mu_min*(QB*QB-1)-1
    assert far == F(4365539341, 137438953472) > 0
    assert F(original["far_field_exact_lower_bound"]) == far

    assert original["columns"] == [[i, min(i+2, 54)] for i in range(0, 55, 3)]
    assert [r["columns"] for r in original["runs"]] == original["columns"]
    successful = [r for r in original["runs"] if r["success"] is True]
    failed = [r for r in original["runs"] if r["success"] is False]
    assert len(successful) == 18 and len(failed) == 1
    assert failed[0]["columns"] == [24, 26]
    failed_path = HERE / failed[0]["receipt"]
    assert sha(failed_path) == failed[0]["sha256"]
    failed_text = failed_path.read_text()
    assert failed_text.startswith(f"Certificate SHA256: {BASE_SHA}\n")
    assert "UNRESOLVED:" in failed_text and "Exit code: 1\n" in failed_text
    assert re.search(r"^VERIFIED ", failed_text, re.M) is None
    inherited = []
    checked = []
    for run in successful:
        first, last = run["columns"]
        checked.append(check_completed_receipt(run, first, last, BASE_SHA))
        inherited.extend(range(first, last+1))
    assert inherited == repair["inherited_verified_columns"]
    assert len(inherited) == 52 and set(inherited).isdisjoint({24, 25, 26})
    assert repair["new_columns"] == [24, 25, 26]
    assert [run["column"] for run in repair["runs"]] == [24, 25, 26]
    for run in repair["runs"]:
        column = run["column"]
        checked.append(check_completed_receipt(run, column, column, REPAIRED_SHA, True))
    covered = inherited + [r["column"] for r in repair["runs"]]
    assert Counter(covered) == Counter(range(55))
    assert failed_path.name not in {r["receipt"] for r in checked}

    q, s = F(43, 52), F(80915404, 10**8)
    residual = residual_at(base, q, s)
    enclosure = strict_decimal_enclosure(residual)
    margin = strict_decimal_enclosure(residual + Interval.exact(DELTA))
    assert enclosure == Interval(F(-3477153923, 25000000000000),
                                 F(-139086156919, 10**15))
    assert margin == Interval(F(-850792221, 50000000000000),
                              F(-17015844419, 10**15))
    assert margin.hi < 0
    repaired_point = residual_at(repaired, q, s)
    repair_at_point = spline_at(differences, q, True)
    assert repaired_point == residual + Interval.exact(repair_at_point)
    assert repair_at_point == F(1, 32768)
    assert (repaired_point + Interval.exact(DELTA)).lo > 0

    record = {
        "status": "exact repair, point obstruction, and recorded coverage audit passed",
        "scope": "Full scalar certificate follows from the completed recorded interval runs, their numerical assumptions, exact monotone transfer, and the exact far-field bound.",
        "checker_sha256": sha(Path(__file__)),
        "exact_interval_dependency_sha256": sha(HERE / "point_obstruction.py"),
        "base_sha256": BASE_SHA, "repaired_sha256": REPAIRED_SHA,
        "verifier_sha256": VERIFIER_SHA,
        "base_manifest_sha256": sha(base_manifest_path),
        "repair_manifest_sha256": sha(repair_manifest_path),
        "original_october_2_data_sha256": OLD_SHA,
        "arithmetic": "Fraction and integer isqrt only in this checker; decimals are diagnostic",
        "sqrt_bits": SQRT_BITS,
        "input_checks": {"compact_knots": 209, "mu_knots": 33, "kappas": 57,
                         "active_kappas": 33, "maximum_numerator": maximum,
                         "compact_support_endpoint": "13/2", "knots": "i/32",
                         "knot_value_denominator": SCALE,
                         "nonnegative_knots_and_zero_last_compact_knots": True,
                         "all_integer_inputs_below_2_to_52": True,
                         "dyadic_arguments_and_exact_kappa_squares": True,
                         "reconstructed_converted_input_hashes_match": True},
        "repair": {"changed_indices_zero_based": [26, 27], "numerator_increments": [32768, 32768],
                   "all_other_arrays_identical": True, "pointwise_V_domination": True,
                   "cost_increase": rational_record(cost_increase)},
        "costs": {name: rational_record(value) for name, value in
                  zip(["V", "G", "W", "total"], cost_repaired)},
        "delta": rational_record(DELTA), "rho": rational_record(RHO),
        "coefficient": rational_record(coefficient),
        "gain_over_starting_coefficient": rational_record(coefficient-old_coefficient),
        "gain_over_tightened_old_witness": rational_record(coefficient-tightened_coefficient),
        "strictness": {"V_at_zero": rational_record(v0),
                       "V_lower_on_0_to_1_over_32": rational_record(first_segment_lower),
                       "analytic_argument_reviewed": "A constant cannot lie in a finite Dirichlet eigenspace span: it would belong to H_0^1 with zero weak gradient, contrary to Poincare. The finite ordinary Bessel deficit is continuous and positive near zero; V is positive there. This makes the integrated dual inequality strict."},
        "far_field": {"q_at_least": rational_record(QB), "mu_min": rational_record(mu_min),
                      "exact_residual_lower_bound": rational_record(far)},
        "compact_cover": {"s_range": "(0,1]", "q_range": "(0,55/32]",
                          "column_width": "1/32", "columns_covered_exactly_once": sorted(covered),
                          "inherited_columns": inherited, "fresh_columns": [24, 25, 26],
                          "complete_receipts_used": checked,
                          "total_boxes_in_completed_runs": sum(r["boxes"] for r in checked),
                          "total_leaves_in_completed_runs": sum(r["leaves"] for r in checked),
                          "maximum_depth": max(r["max_depth"] for r in checked),
                          "tree_and_exact_dyadic_area_accounting_passed": True,
                          "failed_receipt_excluded": {"receipt": failed_path.name, "sha256": sha(failed_path)},
                          "partial_failed_run_reused": False},
        "unrepaired_point_obstruction": {
            "q": rational_record(q), "s": rational_record(s),
            "residual": interval_record(enclosure), "residual_plus_delta": interval_record(margin),
            "conclusion": "The unrepaired witness violates the desired inequality at this exact point.",
            "repair_increment_at_point": rational_record(repair_at_point),
            "repaired_margin": interval_record(strict_decimal_enclosure(
                repaired_point + Interval.exact(DELTA)))},
        "analytic_chain_reviewed": [
            "Nonempty bounded open planar domain, Friedrichs Dirichlet spectrum with multiplicity; no boundary regularity or connectedness assumption.",
            "D=partial_1+i partial_2 preserves the H_0^1 energy inner product by zero extension and Plancherel, so D u_j/sqrt(lambda_j) is orthonormal.",
            "Its Bessel inequality gives sum_j (q^2/s_j^2) f_j(q)<=1; ordinary Bessel and the audited Doppler inequality give the other nonnegative caps.",
            "Finite summation and the two finite Fourier moments cancel mu(s_j)(q^2-s_j^2); all terms have the required integrability.",
            "The certified scalar inequality yields rho*m/Q<C by the positive ordinary-cap deficit, so lambda_k>(4*rho/C)*pi*k/A for every k.",
        ],
        "numerical_assumptions_retained": [
            "IEEE binary64 round-to-nearest basic operations and correctly rounded sqrt.",
            "Recorded compilation flags exclude fast math and floating-point contraction.",
            "The pinned C++ verifier implements valid outward enclosures; this was source-reviewed, not formally verified.",
            "Receipt hashes establish identity and coverage bookkeeping, not independent evidence that an arbitrary receipt is truthful.",
        ],
        "checks_not_performed_by_this_script": [
            "No second execution of the complete C++ interval runs.",
            "No machine-checked proof of the analytic theorem or of the C++ compiler/hardware.",
            "No claim that a passing single point establishes a global inequality.",
        ],
    }
    output = HERE / "repair_exact_checks.json"
    output.write_text(json.dumps(record, indent=2)+"\n")
    print(json.dumps({"status": record["status"], "coefficient": record["coefficient"],
                      "columns": len(covered), "complete_receipts": len(checked),
                      "unrepaired_residual": record["unrepaired_point_obstruction"]["residual"]}, indent=2))


if __name__ == "__main__":
    main()
