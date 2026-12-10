#!/usr/bin/env python3
"""Compare the retained reconstruction with separately recorded historical values."""

import json
from pathlib import Path


def main():
    directory = Path(__file__).resolve().parent
    current = json.loads((directory / "reconstructed_results.json").read_text())
    original = json.loads((directory / "original_reported_results.json").read_text())
    comparisons = []
    for family, keys, metrics in (
        ("rank_one_cases", ("domain", "n", "modulation_angles"),
         ("trace_Gamma_squared",)),
        ("old_profile_cases", ("radial_nodes", "angular_nodes"),
         ("normalized_trace_integral", "normalized_squared_lower_integral")),
    ):
        old_cases = {tuple(case[k] for k in keys): case
                     for case in original[family]}
        new_cases = {tuple(case[k] for k in keys): case
                     for case in current[family]}
        if set(old_cases) != set(new_cases):
            raise ValueError("Original and reconstructed parameter sets differ")
        for key, new in new_cases.items():
            old = old_cases[key]
            for metric in metrics:
                comparisons.append({
                    "family": family,
                    "parameters": dict(zip(keys, key)),
                    "metric": metric,
                    "original_reported": old[metric],
                    "reconstructed": new[metric],
                    "absolute_difference": abs(old[metric] - new[metric]),
                })
    largest = max(item["absolute_difference"] for item in comparisons)
    print(json.dumps({
        "scope": "agreement with historical floating-point reports only",
        "not_certified": "No assertion of continuum or quadrature error bounds",
        "principal_quantities_compared": len(comparisons),
        "maximum_absolute_difference": largest,
        "all_principal_differences_below_1e_12": largest < 1e-12,
        "comparisons": comparisons,
        "error_indicator_note": "Norm/overlap errors were originally reported at fewer digits and are retained separately without a comparison threshold",
    }, indent=2, allow_nan=False))
    raise SystemExit(0 if largest < 1e-12 else 1)


if __name__ == "__main__":
    main()
