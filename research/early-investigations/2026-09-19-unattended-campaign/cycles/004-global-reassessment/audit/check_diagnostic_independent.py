#!/usr/bin/env python3
"""Independent floating consistency check, explicitly not certification.

Reassembles projected blocks with endpoint-integral coefficients and analytic
resonant values; checks reported spectra through invariants and unpivoted LDL.
No source module is executed and no audited file is overwritten.
"""
import cmath
import hashlib
import json
import math
from pathlib import Path

PI = math.pi
ENERGY = float(24991 / 900) * PI**2
WIDTH = 0.1
LEFT = (0.25, 0.65)


def coefficient(xi, order, left, resonant):
    beta = order * PI / WIDTH
    phase = cmath.exp(1j * xi * left)
    if resonant:
        integral = 0.5j * WIDTH
    else:
        integral = beta * (1 - (-1)**order * cmath.exp(1j * xi * WIDTH))
        integral /= beta**2 - xi**2
    return math.sqrt(2 / WIDTH) * phase * integral


def diagonal(xi, depth):
    gap = xi**2 - ENERGY
    if gap > 0:
        root = math.sqrt(gap)
        return root * (1 + math.exp(-2 * depth * root)) / (1 - math.exp(-2 * depth * root))
    if gap < 0:
        root = math.sqrt(-gap)
        return root * math.cos(depth * root) / math.sin(depth * root)
    return 1 / depth


def assemble(orders, cutoff):
    ports = [(left, order) for left in LEFT for order in range(1, orders + 1)]
    size = len(ports)
    matrix = [[0.0] * (2 * size) for _ in range(2 * size)]
    for mode in range(cutoff + 1):
        xi = 2 * PI * mode
        vector = [coefficient(xi, r, left, mode == 5 * r) for left, r in ports]
        weight = diagonal(xi, 1.0) * (1 if mode == 0 else 2)
        for i, v in enumerate(vector):
            for j, w in enumerate(vector):
                matrix[i][j] += weight * (v.real * w.real + v.imag * w.imag)
    for mode in range(1, cutoff + 1):
        xi = PI * mode / 0.8
        vector = [
            math.sqrt(2 / 0.8) * (
                cmath.exp(-1j * xi * 0.1) *
                coefficient(xi, r, left, mode == 8 * r)
            ).imag
            for left, r in ports
        ]
        weight = diagonal(xi, 0.6)
        for i, v in enumerate(vector):
            for j, w in enumerate(vector):
                matrix[size + i][size + j] += weight * v * w
    for i, (left, order) in enumerate(ports):
        xi = order * PI / WIDTH
        root = math.sqrt(xi**2 - ENERGY)
        depth = 0.05
        diag = diagonal(xi, depth)
        off = -2 * root * math.exp(-depth * root) / (1 - math.exp(-2 * depth * root))
        matrix[i][i] += diag
        matrix[size + i][size + i] += diag
        matrix[i][size + i] = matrix[size + i][i] = off
    return matrix


def pivots(matrix):
    work = [row[:] for row in matrix]
    diagonal_pivots = []
    for i in range(len(work)):
        pivot = work[i][i]
        assert pivot > 0  # floating diagnostic only
        diagonal_pivots.append(pivot)
        for j in range(i + 1, len(work)):
            for k in range(j, len(work)):
                value = work[j][k] - work[j][i] * work[k][i] / pivot
                work[j][k] = work[k][j] = value
    return diagonal_pivots


def main():
    audit = Path(__file__).resolve().parent
    source = audit.parent
    stored = json.loads((source / "shared_chamber_output.json").read_text())
    rows = []
    for case in stored["cases"]:
        matrix = assemble(case["local_traces"], case["horizontal_cutoff"])
        size = len(matrix)
        difference = max(
            abs(matrix[i][j] - case["matrix"][i][j])
            for i in range(size) for j in range(size)
        )
        scale = max(abs(value) for row in matrix for value in row)
        assert difference < 1e-9 * max(1.0, scale)
        ps = pivots(matrix)
        trace_error = abs(sum(matrix[i][i] for i in range(size)) - sum(case["eigenvalues"]))
        square_error = abs(
            sum(matrix[i][j] * matrix[j][i] for i in range(size) for j in range(size)) -
            sum(value**2 for value in case["eigenvalues"])
        )
        assert trace_error < 1e-8 * max(1.0, scale)
        assert square_error < 1e-8 * max(1.0, scale**2)
        beta_sum = sum((r * PI / WIDTH)**2 for r in range(1, case["local_traces"] + 1))
        strip_tail = 64 * beta_sum / (9 * WIDTH * PI**3 * case["horizontal_cutoff"]**2)
        chamber_tail = 512 * 0.8**2 * beta_sum / (9 * WIDTH * PI**3 * case["horizontal_cutoff"]**2)
        assert math.isclose(strip_tail, case["positive_tail_norm_bounds"]["strip"], rel_tol=1e-14)
        assert math.isclose(chamber_tail, case["positive_tail_norm_bounds"]["chamber"], rel_tol=1e-14)
        rows.append({
            "local_traces": case["local_traces"],
            "cutoff": case["horizontal_cutoff"],
            "dimension": size,
            "max_entry_difference": difference,
            "minimum_float_LDL_pivot": min(ps),
            "trace_invariant_error": trace_error,
            "squared_trace_invariant_error": square_error,
        })
    result = {
        "status": "Independent floating reassembly and consistency checks passed; not interval certification.",
        "source_sha256": {
            name: hashlib.sha256((source / name).read_bytes()).hexdigest()
            for name in ["DIAGNOSTIC.md", "shared_chamber_test.py", "shared_chamber_output.json"]
        },
        "cases": rows,
    }
    (audit / "diagnostic_independent.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
