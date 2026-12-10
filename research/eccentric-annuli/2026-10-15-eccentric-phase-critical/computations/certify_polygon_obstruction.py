#!/usr/bin/env python3
"""Arb matrix and exact cyclotomic certificates for the degree-eight obstruction.

This certifies the finite mathematical inputs to the asymptotic realization
proof in RESULT.md. It does not produce a finite Bessel counterexample.
"""
import json, hashlib
from pathlib import Path
from fractions import Fraction
from flint import arb, acb, fmpz_poly, fmpz_mat, ctx

HERE=Path(__file__).resolve().parent
ORBIT_DATA=[(2,1,0,2),(3,1,1,1),(4,1,2,1),(4,2,0,4),
    (5,1,3,1),(5,2,4,1),(6,1,0,3),(6,2,1,2),(6,3,0,6),
    (7,1,5,1),(7,2,6,1),(7,3,7,1),
    (8,1,8,1),(8,2,2,2),(8,3,9,1),(8,4,0,8)]
OUTER=[617,729,5872,1206,3863,5154,2607,2075,2923,1998]
INNER=[5391,3661,3310,3804,1490,3843,3315,1284,701,2766]

def matrix_certificate():
    ctx.prec=256
    pi=arb.pi(); imaginary=acb(0,1)
    outer=[arb(x)/1000 for x in OUTER]; inner=[arb(x)/1000 for x in INNER]
    h=[acb(arb(1)/2)]+[imaginary/(pi*n) for n in range(1,9)]
    for n,ell,b,q in ORBIT_DATA:
        multiplicity=1 if 2*ell==n else 2
        amp=multiplicity*(pi*(pi*ell/n).sin()/n).sqrt()
        maslov=(imaginary*(pi*n/2+pi/4)).exp()
        difference=(imaginary*q*outer[b]).exp()-(imaginary*q*inner[b]).exp()
        h[n]+=amp*maslov*difference/(2*pi*imaginary*n)
    # Verify Toeplitz(h) > (1/50) I by interval LDL*, without eigenvalue solvers.
    A=[[h[i-j] if i>=j else h[j-i].conjugate() for j in range(9)] for i in range(9)]
    L=[[acb(0) for _ in range(9)] for _ in range(9)]; pivots=[]
    for i in range(9):
        diagonal=arb(1)/2-arb(1)/50
        for k in range(i):
            diagonal-=(L[i][k].real**2+L[i][k].imag**2)*pivots[k]
        assert diagonal>0, (i,diagonal)
        pivots.append(diagonal);L[i][i]=acb(1)
        for j in range(i+1,9):
            numerator=A[j][i]
            for k in range(i):numerator-=L[j][k]*L[i][k].conjugate()*pivots[k]
            L[j][i]=numerator/diagonal
    return dict(precision_bits=ctx.prec,strict_lower_bound='1/50',
        outer_phase_numerators=OUTER,inner_phase_numerators=INNER,phase_denominator=1000,
        coefficients=[str(z) for z in h],ldl_pivots=[str(x) for x in pivots])

def cyclotomic_certificate():
    # Embed all ten real lengths in Q[z]/Phi_1680, z=exp(2pi i/1680).
    # c sin(2pi a/1680) = (c/2)(z^a-z^-a)z^-420.
    order=1680; modulus=fmpz_poly.cyclotomic(order)
    def monomial(e):return fmpz_poly([0]*(e%order)+[1])
    def sine(c,a):return ((monomial(a+1260)-monomial(-a+1260))*(c//2))%modulus
    polys=[fmpz_poly([2]),sine(6,280),sine(8,210),sine(10,168),sine(10,336),
           sine(14,120),sine(14,240),sine(14,360),sine(16,105),sine(16,315)]
    # Select an exact nonsingular 10x10 coefficient minor by rational elimination.
    basis=[]; selected=[]
    for row_index in range(modulus.degree()):
        row=[Fraction(int(p[row_index])) for p in polys]
        for pivot,old in basis:
            factor=row[pivot]
            row=[a-factor*b for a,b in zip(row,old)]
        pivot=next((i for i,x in enumerate(row) if x),None)
        if pivot is None:continue
        factor=row[pivot]; row=[x/factor for x in row]
        basis.append((pivot,row));selected.append(row_index)
        if len(basis)==10:break
    assert len(basis)==10
    minor=[[int(p[i]) for p in polys] for i in selected]
    determinant=fmpz_mat(minor).det();assert determinant!=0
    return dict(cyclotomic_order=order,cyclotomic_degree=modulus.degree(),
        coefficient_rows=selected,minor=minor,determinant=str(determinant),rank=10,
        lengths=['2','3 sqrt(3)','4 sqrt(2)','10 sin(pi/5)','10 sin(2pi/5)',
                 '14 sin(pi/7)','14 sin(2pi/7)','14 sin(3pi/7)',
                 '16 sin(pi/8)','16 sin(3pi/8)'])

if __name__=='__main__':
    receipt=dict(status='rigorous interval positive-definiteness and exact rational independence; realization proof is analytic',
        producer_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        matrix=matrix_certificate(),cyclotomic=cyclotomic_certificate())
    (HERE/'polygon_obstruction_certificate.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print('matrix > (1/50) I; exact length rank',receipt['cyclotomic']['rank'],
          'minor determinant',receipt['cyclotomic']['determinant'])
