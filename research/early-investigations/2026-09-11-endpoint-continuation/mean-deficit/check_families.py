#!/usr/bin/env python3
"""Check explicit finite matrices against derived formulas; no spectral solver.

Decimal arithmetic is high-precision diagnostic arithmetic, not an interval or
Lean certificate. The arbitrary-size proofs are in RESULT.md.
"""

from decimal import Decimal as D, localcontext
import json
from pathlib import Path


def matrix_check(matrix, excluded, expected_j, name):
    size = len(matrix)
    one = D(1)
    identity = [[one if i == j else D(0) for j in range(size)] for i in range(size)]
    projection = [[identity[i][j] - excluded[i] * excluded[j]
                   for j in range(size)] for i in range(size)]
    phi = [projection[i][i].sqrt() for i in range(size)]
    rank = size - 1
    norm_error = abs(sum(x*x for x in excluded) - 1)
    projection_error = max(abs(sum(projection[i][k] * projection[k][j]
                                  for k in range(size)) - projection[i][j])
                           for i in range(size) for j in range(size))
    mass = sum(x*x for x in phi)
    trace_hp = sum(matrix[i][j] * projection[j][i]
                   for i in range(size) for j in range(size))
    energy_phi = sum(phi[i] * matrix[i][j] * phi[j]
                     for i in range(size) for j in range(size))
    defect = trace_hp - energy_phi
    error = abs(defect - expected_j)
    assert max(norm_error, projection_error, abs(mass-rank), error) < D('1e-55')
    return {'family': name, 'matrix_size': size, 'rank': rank,
            'mass': str(mass), 'trace_HP': str(trace_hp),
            'energy_phi': str(energy_phi), 'defect_J': str(defect),
            'closed_formula_J': str(expected_j), 'formula_error': str(error),
            'projection_error': str(projection_error)}


def bipartite(r, s):
    size = r+s
    weight = 1 / D(r*s).sqrt()
    matrix = [[D(int(i == j)) for j in range(size)] for i in range(size)]
    for i in range(r):
        for j in range(r, size):
            matrix[i][j] = matrix[j][i] = -weight
    excluded = [1 / D(2*r).sqrt()] * r + [-1 / D(2*s).sqrt()] * s
    expected = D((2*r-1)*(2*s-1)).sqrt() - 1
    return matrix_check(matrix, excluded, expected, 'normalized_K_%d_%d' % (r, s))


def star(n, a):
    size = n+1
    matrix = [[D(0) for _ in range(size)] for _ in range(size)]
    matrix[0][0] = 1-a+a*n
    for j in range(1, size):
        matrix[j][j] = 1
        matrix[0][j] = matrix[j][0] = -a
    excluded = [(D(n) / (n+1)).sqrt()] + [-1 / D(n*(n+1)).sqrt()] * n
    expected = 2*a*(D(n*(n*n+n-1)).sqrt()-n)/(n+1)
    return matrix_check(matrix, excluded, expected, 'killed_star_%d' % n)


def main():
    with localcontext() as context:
        context.prec = 80
        matrices = [bipartite(r, s) for r, s in ((2,2), (2,8), (2,20), (5,5), (10,10))]
        matrices += [star(n, D('0.5')) for n in (2,5,20)]
        asymptotic = []
        for n in (10,100,1000,10000):
            m = D(n+1)
            j = D(6*n-3).sqrt()-1
            asymptotic.append({'n': n, 'planar_K_2_n_J_over_m': str(j/m),
                               'planar_J_over_sqrt_m': str(j/m.sqrt()),
                               'balanced_K_n_n_J_over_m': str(D(2*n-2)/D(2*n-1)),
                               'balanced_delta': str(1/D(2*n-1))})
        output = {'status': 'all explicit matrix checks passed',
                  'precision_digits': context.prec,
                  'scope': 'finite explicit projection/energy arithmetic; no eigensolver, intervals, continuum spectrum or Lean proof',
                  'matrices': matrices, 'closed_formula_asymptotics': asymptotic}
    (Path(__file__).resolve().parent / 'checks.json').write_text(json.dumps(output, indent=2) + '\n')
    print(json.dumps({'status': output['status'], 'matrices': len(matrices),
                      'asymptotic_rows': len(asymptotic), 'scope': output['scope']}, indent=2))


if __name__ == '__main__':
    main()
