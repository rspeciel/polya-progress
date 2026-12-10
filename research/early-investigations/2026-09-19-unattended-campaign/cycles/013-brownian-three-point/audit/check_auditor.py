#!/usr/bin/env python3
"""Independent exact replay of the single frozen cycle013 experiment.

Use rational Gram--Schmidt, unordered multisets with explicit permutations,
centroid-variance costs, and a breakpoint slope sweep. Do not import or execute
the constructor's checker and do not write outside this audit directory.
"""
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations_with_replacement, permutations
from pathlib import Path
import json

AUDIT = Path(__file__).resolve().parent
SOURCE = AUDIT.parent
U = [(1, 0, 0), (0, 1, 0), (0, 0, 1),
     (1, 1, 0), (0, 1, 1), (1, 0, -1)]
LABELS = [(0, 0), (1, 0), (0, 2), (3, 1), (-1, 4), (2, 5)]


def dot(a, b):
    return sum((x * y for x, y in zip(a, b)), F(0))


def main():
    recorded_input = json.loads((SOURCE / "EXPERIMENT_INPUT.json").read_text())
    recorded_output = json.loads((SOURCE / "EXPERIMENT_OUTPUT.json").read_text())
    assert list(map(tuple, recorded_input["U"])) == U
    assert list(map(tuple, recorded_input["planar_labels"])) == LABELS

    orthogonal = []
    for column in zip(*U):
        w = list(map(F, column))
        for v in orthogonal:
            coefficient = dot(w, v) / dot(v, v)
            w = [x - coefficient * y for x, y in zip(w, v)]
        assert dot(w, w) > 0
        orthogonal.append(w)
    assert all(dot(orthogonal[i], orthogonal[j]) == 0
               for i in range(3) for j in range(i))
    norms = [dot(w, w) for w in orthogonal]
    p = [[sum((w[i] * w[j] / norm
               for w, norm in zip(orthogonal, norms)), F(0))
          for j in range(6)] for i in range(6)]
    assert p == [[F(s) for s in row] for row in recorded_input["projection"]]
    assert all(p[i][j] == p[j][i] for i in range(6) for j in range(6))
    assert all(sum(p[i][k] * p[k][j] for k in range(6)) == p[i][j]
               for i in range(6) for j in range(6))
    assert sum(p[i][i] for i in range(6)) == 3

    events = defaultdict(lambda: F(0))
    cost_counts = defaultdict(int)
    triples = {}
    multiset_counts = {1: 0, 3: 0, 6: 0}
    for multiset in combinations_with_replacement(range(6), 3):
        ordered = set(permutations(multiset))
        multiset_counts[len(ordered)] += 1
        for a, b, c in sorted(ordered):
            points = [LABELS[a], LABELS[b], LABELS[c]]
            norm_sum = sum(dot(x, x) for x in points)
            sum_vector = tuple(sum(x[j] for x in points) for j in range(2))
            q = F(norm_sum, 3) - F(dot(sum_vector, sum_vector), 9)
            assert q >= 0
            w = p[a][b] * p[b][c] * p[c][a]
            key = (a, b, c)
            assert key not in triples
            triples[key] = (q, w)
            events[q] += w
            cost_counts[q] += 1
    assert len(triples) == 216
    assert recorded_input["full_ordered_triples"] == 216
    assert sum(events.values()) == 3
    knots = sorted(events)
    assert len(knots) == 20
    assert knots == list(map(F, recorded_input["energy_breakpoints"]))
    assert knots[0] == 0

    slope = sum((w for q, w in events.items() if q > 0), F(0))
    value = F(0)
    previous = F(0)
    evaluations = []
    intervals = []
    for j, energy in enumerate(knots):
        if j:
            intervals.append({
                "left": str(previous), "right": str(energy),
                "slope": str(slope), "left_value": str(value)
            })
            value += (energy - previous) * slope
            slope -= events[energy]
        evaluations.append({"E": str(energy), "F": str(value),
                            "negative": value < 0})
        previous = energy
    assert slope == 0
    assert all(not row["negative"] for row in evaluations)
    assert evaluations == recorded_output["evaluations"]
    assert recorded_output["projection_identity_checked"] is True
    assert F(recorded_output["rank"]) == 3
    assert recorded_output["nonnegative_at_every_knot"] is True

    receipt = {
        "method": "Exact rational Gram-Schmidt; multiset permutations; "
                  "centroid-variance costs; breakpoint slope sweep",
        "orthogonal_column_norms_squared": list(map(str, norms)),
        "projection": [[str(x) for x in row] for row in p],
        "unordered_multisets_by_permutation_count": multiset_counts,
        "distinct_ordered_triples": len(triples),
        "events": [
            {"E": str(q), "triple_count": cost_counts[q],
             "total_cyclic_weight": str(events[q])}
            for q in knots
        ],
        "evaluations": evaluations,
        "intervals": intervals,
        "final_constant_value": str(value),
        "final_slope": str(slope),
        "matches_constructor_exact_values": True,
        "scope": "One fixed projection and fixed labels; all E>=0 only "
                 "by the proved piecewise-affine argument",
        "source_sha256": {
            name: sha256((SOURCE / name).read_bytes()).hexdigest()
            for name in ["ATTEMPT.md", "QUESTION.md", "check_projection.py",
                         "EXPERIMENT_INPUT.json", "EXPERIMENT_OUTPUT.json"]
        }
    }
    output = AUDIT / "exact_receipt.json"
    output.write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps({
        "ordered_triples": len(triples), "knots": len(knots),
        "matches_constructor": True, "all_knots_nonnegative": True,
        "final_constant_value": str(value)
    }))


if __name__ == "__main__":
    main()
