#!/usr/bin/env python3
"""Recheck retained Hodge and angular/Gram diagnostics without writing files.

This preserves the original stored-array arithmetic checks. Historical coverage
inventories and verification receipts are read-only evidence. File integrity is
checked separately by computations/check_artifacts.py; no historical snapshots,
source-reading claims, fresh eigensolves or Lean compilation are produced here.
"""

import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
ENDPOINT = ROOT / "research/early-investigations/2026-09-10-creative-endpoint/computations"


def run_json(path):
    result = subprocess.run([sys.executable, "-B", str(path)], cwd=ROOT,
                            check=True, capture_output=True, text=True)
    return json.loads(result.stdout)


def gram_checks():
    payload = json.loads((ENDPOINT / 'angular-averaging/reconstructed_results.json').read_text())
    output = []
    for case in payload['rank_one_cases']:
        matrix = [[complex(*value) for value in row]
                  for row in case['weighted_column_gram_real_imag']]
        size = len(matrix)
        assert size == case['modulation_angles']
        assert all(len(row) == size for row in matrix)
        hermitian = max(abs(matrix[i][j] - matrix[j][i].conjugate())
                        for i in range(size) for j in range(size))
        trace = 2 / size * sum(matrix[i][i].real for i in range(size))
        trace_squared = 4 / size**2 * sum(abs(z)**2 for row in matrix for z in row)
        trace_error = abs(trace - case['trace_Gamma'])
        trace_squared_error = abs(trace_squared - case['trace_Gamma_squared'])
        assert max(hermitian, trace_error, trace_squared_error) < 1e-12
        output.append({'domain': case['domain'], 'spatial_n': case['n'],
                       'matrix_size': size, 'maximum_hermitian_error': hermitian,
                       'trace_error': trace_error,
                       'trace_squared_error': trace_squared_error})
    return output



def main():
    retained = json.loads((HERE / "verification.json").read_text())
    arithmetic = run_json(HERE / "check_hodge_geometry.py")
    comparison = run_json(ENDPOINT / "angular-averaging/compare_reported.py")
    grams = gram_checks()
    if arithmetic != json.loads((HERE / "hodge_arithmetic.json").read_text()):
        raise ValueError("Hodge arithmetic differs from the retained output")
    if comparison != retained["stored_angular_comparison"]:
        raise ValueError("Angular comparison differs from the retained output")
    if grams != retained["stored_gram_arithmetic"]:
        raise ValueError("Gram arithmetic differs from the retained output")
    print(json.dumps({
        "status": "PASS",
        "hodge_arithmetic_matches_retained": True,
        "angular_comparison_matches_retained": True,
        "stored_gram_arithmetic": grams,
        "gram_arithmetic_matches_retained": True,
        "scope": "Exact finite Hodge arithmetic and consistency of saved floating arrays; no new quadrature, spectral certificate, source-reading audit or Lean compilation.",
    }, indent=2))


if __name__ == "__main__":
    main()
