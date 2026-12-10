#!/usr/bin/env python3
"""Independent exact audit: cell energy assembly and permutation determinants.

Run from the project root with Python 3; no third-party dependencies.
This does not import either constructor or coordinator code.
"""
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path
import subprocess
import sys


def zeros(n):
    return [[Q(0) for _ in range(n)] for _ in range(n)]


def cell_assembly(side, spacing):
    nodes = [(x, y) for y in range(spacing, side, spacing)
             for x in range(spacing, side, spacing)]
    index = {v: j for j, v in enumerate(nodes)}
    k, m = zeros(len(nodes)), zeros(len(nodes))
    # For SW, SE, NE, NW values a,b,c,d, energy of the two triangles is
    # ((b-a)^2+(c-b)^2+(d-c)^2+(a-d)^2)/2.  This follows immediately
    # from their horizontal/vertical affine derivatives, independently
    # of a global stiffness stencil.
    for y in range(0, side, spacing):
        for x in range(0, side, spacing):
            p = [(x,y), (x+spacing,y), (x+spacing,y+spacing), (x,y+spacing)]
            for a,b in ((0,1), (1,2), (2,3), (3,0)):
                if p[a] in index:
                    k[index[p[a]]][index[p[a]]] += Q(1,2)
                if p[b] in index:
                    k[index[p[b]]][index[p[b]]] += Q(1,2)
                if p[a] in index and p[b] in index:
                    k[index[p[a]]][index[p[b]]] -= Q(1,2)
                    k[index[p[b]]][index[p[a]]] -= Q(1,2)
            for tri in ((0,1,2), (0,2,3)):
                for a in tri:
                    for b in tri:
                        if p[a] in index and p[b] in index:
                            m[index[p[a]]][index[p[b]]] += Q(
                                spacing**2 * (2 if a == b else 1), 24)
    return nodes,k,m


def determinant(a):
    """Leibniz determinant via signed partial-permutation subset recurrence.

    For a selected column mask, rows 0,...,popcount(mask)-1 have been
    assigned. Appending column j adds one inversion for every previously
    selected column larger than j. This is neither Gaussian elimination
    nor an LDL computation and assumes no nonzero intermediate pivots.
    """
    n = len(a)
    values = [Q(0)] * (1 << n)
    values[0] = Q(1)
    for mask in range(1 << n):
        row = bin(mask).count('1')
        if row == n:
            continue
        for j in range(n):
            if not (mask & (1 << j)):
                sign = -1 if bin(mask >> (j+1)).count('1') % 2 else 1
                values[mask | (1 << j)] += sign * values[mask] * a[row][j]
    return values[-1]


def leading_determinants(a):
    return [determinant([r[:j] for r in a[:j]]) for j in range(1,len(a)+1)]


def bilinear(a,x,y):
    return sum(x[i]*a[i][j]*y[j] for i in range(len(x)) for j in range(len(y)))


def stringify(value):
    if isinstance(value,Q): return str(value)
    if isinstance(value,dict): return {k:stringify(v) for k,v in value.items()}
    if isinstance(value,(list,tuple)): return [stringify(v) for v in value]
    return value


def main():
    vertices,k,m = cell_assembly(4,1)
    e=Q(7,4)
    h=[[k[i][j]-e*m[i][j] for j in range(9)] for i in range(9)]
    order=[j for j,v in enumerate(vertices) if v != (2,2)]+[vertices.index((2,2))]
    integer_h=[[48*h[i][j] for j in order] for i in order]
    assert all(v.denominator == 1 for row in integer_h for v in row)
    minors=leading_determinants(integer_h)
    assert all(v>0 for v in minors[:8]) and minors[8]<0
    schur=minors[8]/minors[7]/48
    assert schur == Q(-40361,30600)
    pivots=[minors[j]/(minors[j-1] if j else 1)/48 for j in range(9)]
    _,kc,mc=cell_assembly(4,2)
    assert kc == [[4]] and mc == [[2]]
    hc=kc[0][0]-e*mc[0][0]
    assert hc == Q(1,2)

    # Exact coarse-hat values: six edge-midpoints on its support boundary
    # or radial edges. Coarse vertices other than (2,2) are Dirichlet.
    lift=[Q(1,2),Q(1,2),Q(0),Q(1,2),Q(1),Q(1,2),Q(0),Q(1,2),Q(1,2)]
    assert bilinear(k,lift,lift)==4
    assert bilinear(m,lift,lift)==2
    assert bilinear(h,lift,lift)==hc
    ones=[Q(1)]*9
    assert bilinear(k,ones,ones)==12
    assert bilinear(m,ones,ones)==Q(43,6)
    assert bilinear(h,ones,ones)==Q(-13,24)

    # Q_Bloch=diag(1,w,1,w) W/2, w=exp(i*pi/3). Gauge away the
    # diagonal unitary; W consists of parity characters in phase order.
    w=[[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1],[1,-1,-1,1]]
    assert all(sum(w[i][k]*w[j][k] for k in range(4))==(4 if i==j else 0)
               for i in range(4) for j in range(4))
    ks=[Q(1),Q(3),Q(5),Q(7)]
    ms=[Q(5,6),Q(1,2),Q(1,3),Q(1,3)]
    bh=[[sum(Q(w[i][a]*w[j][a],4)*(ks[a]-Q(5,4)*ms[a])
             for a in range(4)) for j in range(4)] for i in range(4)]
    b=[[bh[i][j] for j in (1,2,3)] for i in (1,2,3)]
    bminors=leading_determinants(b)
    assert all(v>0 for v in bminors)
    bschur=determinant(bh)/determinant(b)
    assert bschur==Q(-82555,479002)
    assert bschur==4/sum(1/(ks[j]-Q(5,4)*ms[j]) for j in range(4))
    assert [ks[j]/ms[j] for j in range(4)] == [Q(6,5),Q(6),Q(15),Q(21)]

    _,ak,am=cell_assembly(2,1)
    assert ak==[[4]] and am==[[Q(1,2)]]
    source=Path('research/early-investigations/2026-09-19-unattended-campaign/cycles/006-new-route')
    replay=json.loads(subprocess.check_output(
        [sys.executable,'-B',str(source/'check_exact.py')],text=True))
    saved=json.loads((source/'exact_receipt.json').read_text())
    assert replay==saved
    rf=replay['finite_square']
    assert rf['stiffness']==stringify(k) and rf['mass']==stringify(m)
    assert rf['ordered_pencil']==stringify([[v/48 for v in row] for row in integer_h])
    assert rf['ldl_diagonal']==stringify(pivots)
    print(json.dumps(stringify({
        'method':'independent cell edge energy, consistent triangle mass, subset-permutation determinants',
        'source_sha256':{name:hashlib.sha256((source/name).read_bytes()).hexdigest()
                         for name in ['RESULT.md','check_exact.py','exact_receipt.json']},
        'finite_integer_pencil':integer_h,
        'finite_integer_leading_determinants':minors,
        'fine_pivot_ratios_from_determinants':pivots,
        'finite_schur':schur,
        'coarse_physical_pencil':hc,
        'coarse_hat_fine_coefficients':lift,
        'coarse_hat_verified_mass':bilinear(m,lift,lift),
        'coarse_hat_verified_stiffness':bilinear(k,lift,lift),
        'bloch_gauged_pencil':bh,
        'bloch_deleted_principal_leading_determinants':bminors,
        'bloch_schur':bschur,
        'activation_eigenvalue':ak[0][0]/am[0][0],
        'constructor_receipt_replayed_identically':True,
        'finite_matrices_and_LDL_diagonal_independently_matched':True
    }),indent=2))


if __name__=='__main__': main()
