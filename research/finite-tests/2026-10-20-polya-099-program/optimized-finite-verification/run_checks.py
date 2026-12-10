#!/usr/bin/env python3
"""Run the exact local-lemma checks, not the universal 99% verification.

Uses only the Python standard library. Children run with -B -O; their
checks remain enabled and no bytecode caches are created. Results go to
stdout only. Existing certificate and benchmark JSON files are untouched.
Use --benchmark to include the small exact edge-cache timing experiment.
"""

import sys

sys.dont_write_bytecode = True

from argparse import ArgumentParser
from fractions import Fraction as F
import json
from pathlib import Path
import subprocess
from time import perf_counter


REQUIRED = (
    "verify_global_parameters.py",
    "verify_spectral_parameters.py",
    "verify_cr_constant.py",
    "verify_hull_two_layers.py",
    "check_edge_updates.py",
    "verify_hull_envelopes.py",
)
BENCHMARK = "benchmark_edge_cache.py"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def validate(name, data):
    require(isinstance(data, dict) and bool(data), "expected a nonempty JSON object")
    if "accepted" in data:
        require(data["accepted"] is True, "checker did not report accepted:true")
    if name == "verify_global_parameters.py":
        require(F(data["parameters"]["beta"]) == F(99, 100), "target is not 99%")
        require(F(data["global_ratio_upper_exact"]) < 1, "global budget failed")
        require(F(data["bulk_ratio_exact"]) < 1, "global bulk budget failed")
        require(data["J"] > 0, "invalid localized rank cap")
    elif name == "verify_spectral_parameters.py":
        require(F(data["bernstein_minimum_exact"]) >
                F(data.get("required_bernstein_margin", "0")), "bulk margin failed")
        require(F(data["combined_ratio_exact"]) < 1, "spectral area budget failed")
        hole = data["neumann_hole"]
        require(F(hole["C_upper_exact"]) < F(hole["C_max"]) < 1,
                "missing-set positivity bound failed")
        require(F(hole["lambda_lower_exact"]) > 1, "missing-set gap failed")
    elif name == "verify_cr_constant.py":
        require(data["accepted"] is True and
                data["all_leading_principal_minors_positive"] is True,
                "CR constant certificate failed")
        require(data["matrix_dimension"] == 105, "unexpected CR certificate dimension")
    elif name == "verify_hull_two_layers.py":
        require(data["accepted"] is True, "hull locality certificate failed")
        require(F(data["one_layer_range"]) == F(7, 18) and
                F(data["two_layer_range"]) == F(19, 30), "unexpected locality ranges")
    elif name == "verify_hull_envelopes.py":
        require(data["idempotence_one_ring_and_convex_support"] == "passed" and
                data["acceptance_remains_active_under_python_O"] is True,
                "hull envelope certificate failed")
        require(all(count["lower"] == count["upper"] > 0
                    for count in data["square_counts"].values()),
                "hull envelope square-count interval is ambiguous")
    elif name in ("check_edge_updates.py", BENCHMARK):
        require(data["subsets_checked"] == 1 << data["uncertain_edges"],
                "edge-subset coverage is incomplete")
        histogram = data.get("negative_count_histogram", data.get("domain_count_histogram"))
        require(isinstance(histogram, dict) and
                sum(histogram.values()) == data["subsets_checked"],
                "edge-count histogram is inconsistent")


def compact_details(data):
    keys = (
        "accepted", "J", "active_dimension_after_local_boundary_cosine_elimination",
        "global_margin_ppm", "a", "rho_bulk", "bernstein_minimum_decimal",
        "remaining_margin_ppm", "matrix_dimension", "all_leading_principal_minors_positive",
        "one_layer_range", "two_layer_range", "minimum_stable_hole_cells",
        "uncertain_edges", "subsets_checked", "recursive_symmetric_entry_updates",
        "shared_symmetric_entry_updates", "shared_traversal_seconds",
        "fresh_principal_ldl_seconds", "fresh_over_shared_time_ratio",
        "cases_checked", "instances_checked", "families_checked",
        "connected_seed_comparisons", "supersets_per_seed_comparison",
        "idempotence_one_ring_and_convex_support",
    )
    return {key: data[key] for key in keys if key in data}


def run_one(directory, name, timeout):
    started = perf_counter()
    entry = {"script": name}
    data = None
    try:
        require((directory / name).is_file(), "checker file is missing")
        process = subprocess.run(
            [sys.executable, "-B", "-O", str(directory / name)],
            cwd=directory, capture_output=True, text=True, encoding="utf-8",
            errors="replace", timeout=timeout, check=False,
        )
        entry["exit_status"] = process.returncode
        require(process.returncode == 0,
                (process.stderr or process.stdout or "checker exited unsuccessfully")[-2000:])
        data = json.loads(process.stdout)
        validate(name, data)
        entry.update(status="passed", details=compact_details(data))
        if process.stderr.strip():
            entry["stderr"] = process.stderr.strip()[-2000:]
    except (OSError, subprocess.TimeoutExpired, ValueError, KeyError, TypeError,
            ArithmeticError) as error:
        entry.update(status="failed", error=str(error))
        data = None
    entry["wall_seconds"] = round(perf_counter() - started, 6)
    return entry, data


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--benchmark", action="store_true", help="include the small exact timing run")
    parser.add_argument("--timeout", type=float, default=60,
                        help="maximum seconds per checker (default: 60)")
    args = parser.parse_args()
    if args.timeout <= 0:
        parser.error("--timeout must be positive")
    started = perf_counter()
    directory = Path(__file__).resolve().parent
    names = list(REQUIRED)
    if args.benchmark:
        names.append(BENCHMARK)
    entries, outputs = [], {}
    for name in names:
        entry, data = run_one(directory, name, args.timeout)
        entries.append(entry)
        if data is not None:
            outputs[name] = data

    agreement = "unavailable"
    if all(name in outputs for name in REQUIRED[:2]):
        global_data, spectral = (outputs[name] for name in REQUIRED[:2])
        agreement = "passed"
        parameters = global_data["parameters"]
        try:
            same = (all(F(parameters[key]) == F(spectral[key])
                        for key in ("a", "theta", "delta", "rho_bulk")) and
                    F(global_data["bulk_ratio_exact"]) == F(spectral["combined_ratio_exact"]))
        except (KeyError, ValueError, TypeError, ArithmeticError):
            same = False
        if not same:
            agreement = "failed"
    passed = all(entry["status"] == "passed" for entry in entries) and agreement == "passed"
    print(json.dumps({
        "scope": "Local lemmas and parameter certificates only; not the universal 99% verification",
        "universal_verification_completed": False,
        "all_checks_passed": passed,
        "global_spectral_parameter_agreement": agreement,
        "benchmark_included": args.benchmark,
        "required_exact_checkers": len(REQUIRED),
        "checks": entries,
        "total_wall_seconds": round(perf_counter() - started, 6),
    }, indent=2))
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
