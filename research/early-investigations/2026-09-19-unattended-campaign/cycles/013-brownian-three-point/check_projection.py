#!/usr/bin/env python3
"""The single prescribed rational projection test; preparation precedes evaluation."""
from fractions import Fraction as F
from pathlib import Path
import argparse
import json

ROOT = Path(__file__).resolve().parent
U_ROWS = [[1, 0, 0], [0, 1, 0], [0, 0, 1],
          [1, 1, 0], [0, 1, 1], [1, 0, -1]]
LABELS = [[0, 0], [1, 0], [0, 2], [3, 1], [-1, 4], [2, 5]]


def transpose(a):
    return list(map(list, zip(*a)))


def multiply(a, b):
    return [[sum(x*y for x, y in zip(row, column)) for column in transpose(b)]
            for row in a]


def inverse(a):
    n = len(a)
    b = [[F(x) for x in row]+[F(i == j) for j in range(n)]
         for i, row in enumerate(a)]
    for j in range(n):
        pivot = next(i for i in range(j, n) if b[i][j])
        b[j], b[pivot] = b[pivot], b[j]
        scale = b[j][j]
        b[j] = [x/scale for x in b[j]]
        for i in range(n):
            if i != j:
                factor = b[i][j]
                b[i] = [x-factor*y for x, y in zip(b[i], b[j])]
    return [row[n:] for row in b]


def costs(labels):
    n = len(labels)
    distances = [[sum(F(x-y)**2 for x, y in zip(a, b)) for b in labels]
                 for a in labels]
    return {(a, b, c): (distances[a][b]+distances[b][c]+distances[c][a])/9
            for a in range(n) for b in range(n) for c in range(n)}


def prepare():
    u = [[F(x) for x in row] for row in U_ROWS]
    gram = multiply(transpose(u), u)
    p = multiply(multiply(u, inverse(gram)), transpose(u))
    knots = sorted(set(costs(LABELS).values()))
    payload = {
        'status': 'Prescribed inputs saved before any F evaluation',
        'U': U_ROWS, 'planar_labels': LABELS,
        'projection': [[str(x) for x in row] for row in p],
        'energy_breakpoints': [str(x) for x in knots],
        'full_ordered_triples': len(U_ROWS)**3,
        'scope': 'One fixed rank3 dimension6 example; no parameter search',
    }
    (ROOT/'EXPERIMENT_INPUT.json').write_text(json.dumps(payload, indent=2)+'\n')
    print('Prepared fixed inputs and all', len(knots), 'breakpoints; F not evaluated.')


def evaluate():
    payload = json.loads((ROOT/'EXPERIMENT_INPUT.json').read_text())
    assert payload['U'] == U_ROWS and payload['planar_labels'] == LABELS
    p = [[F(x) for x in row] for row in payload['projection']]
    n = len(p)
    assert p == transpose(p) and multiply(p, p) == p
    rank = sum(p[i][i] for i in range(n))
    assert rank == 3
    q = costs(payload['planar_labels'])
    knots = list(map(F, payload['energy_breakpoints']))
    assert knots == sorted(set(q.values()))
    weights = {(a, b, c): p[a][b]*p[b][c]*p[c][a]
               for a, b, c in q}
    assert sum(weights.values()) == rank
    evaluations = []
    for energy in knots:
        value = sum(weights[triple]*min(energy, cost) for triple, cost in q.items())
        evaluations.append({'E': str(energy), 'F': str(value), 'negative': value < 0})
    all_nonnegative = all(not row['negative'] for row in evaluations)
    output = {
        'arithmetic': 'fractions.Fraction only; all216 ordered triples included',
        'projection_identity_checked': True, 'rank': str(rank),
        'evaluations': evaluations,
        'nonnegative_at_every_knot': all_nonnegative,
        'consequence': ('Nonnegative for every E>=0 for these fixed inputs only, by piecewise affinity'
                        if all_nonnegative else 'Exact finite countermodel at a listed negative knot'),
        'universal_projection_claim': 'not established by a passing fixed example',
    }
    (ROOT/'EXPERIMENT_OUTPUT.json').write_text(json.dumps(output, indent=2)+'\n')
    print(json.dumps({'knots': len(knots), 'all_nonnegative': all_nonnegative,
                      'negative_knots': [r for r in evaluations if r['negative']]}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('action', choices=['prepare', 'evaluate'])
    args = parser.parse_args()
    prepare() if args.action == 'prepare' else evaluate()
