#!/usr/bin/env python3
"""Independent determinant/repetition audit of the degree-eight obstruction.

Reconstructs all polygon repetitions in a cyclotomic field and uses
320-bit leading determinants instead of the producer's LDL recursion.
This checks finite inputs, not an explicitly located Bessel shell.
"""
from pathlib import Path
import hashlib
import json
from flint import arb, acb, acb_mat, fmpz_poly, fmpz_mat, ctx

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
PRODUCER = ROOT / '2026-10-15-eccentric-phase-critical'


def main():
    ctx.prec = 320
    order = 1680
    modulus = fmpz_poly.cyclotomic(order)

    def monomial(power):
        return fmpz_poly([0] * (power % order) + [1])

    def sine(length, exponent):
        return (length // 2 *
                (monomial(exponent + 1260) - monomial(-exponent + 1260))) % modulus

    bases = [fmpz_poly([2])]
    bases += [sine(c, e) for c, e in
              [(6, 280), (8, 210), (10, 168), (10, 336),
               (14, 120), (14, 240), (14, 360), (16, 105), (16, 315)]]
    rows = [0, 4, 5, 20, 28, 31, 60, 70, 84, 100]
    minor = fmpz_mat([[int(p[i]) for p in bases] for i in rows])
    determinant = minor.det()
    assert determinant == -52684800

    alpha = [arb(v) / 1000 for v in
             [617, 729, 5872, 1206, 3863, 5154, 2607, 2075, 2923, 1998]]
    beta = [arb(v) / 1000 for v in
            [5391, 3661, 3310, 3804, 1490, 3843, 3315, 1284, 701, 2766]]
    pi, ii = arb.pi(), acb(0, 1)
    coeff = [acb(arb(1) / 2)]
    repetitions = []
    for n in range(1, 9):
        value = ii / (pi * n)
        for ell in range(1, n // 2 + 1):
            assert (order * ell) % (2 * n) == 0
            polygon = sine(2 * n, order * ell // (2 * n))
            matches = [(b, q) for b, p in enumerate(bases)
                       for q in range(1, 9) if polygon == q * p]
            assert len(matches) == 1
            b, q = matches[0]
            repetitions.append([n, ell, b, q])
            factor = 1 if 2 * ell == n else 2
            amplitude = factor * (pi * (pi * ell / n).sin() / n).sqrt()
            phase = (ii * (pi * n / 2 + pi / 4)).exp()
            shell = (ii * q * alpha[b]).exp() - (ii * q * beta[b]).exp()
            value += amplitude * phase * shell / (2 * pi * ii * n)
        coeff.append(value)

    matrix = [[coeff[i-j] if i >= j else coeff[j-i].conjugate()
               for j in range(9)] for i in range(9)]
    for i in range(9):
        matrix[i][i] -= arb(1) / 50
    leading_determinants = []
    for size in range(1, 10):
        det = acb_mat([row[:size] for row in matrix[:size]]).det()
        assert det.imag.contains(0)
        assert det.real > 0
        leading_determinants.append(str(det.real))

    receipt = {
        'status': 'all independent finite checks passed',
        'precision_bits': ctx.prec,
        'source_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'producer_source_sha256': hashlib.sha256(
            (PRODUCER / 'computations/certify_polygon_obstruction.py').read_bytes()).hexdigest(),
        'producer_receipt_sha256': hashlib.sha256(
            (PRODUCER / 'computations/polygon_obstruction_certificate.json').read_bytes()).hexdigest(),
        'cyclotomic_degree': modulus.degree(),
        'independence_minor_determinant': str(determinant),
        'independently_reconstructed_repetitions': repetitions,
        'strict_matrix_bound': 'G > I/50',
        'leading_determinants_of_G_minus_I_over_50': leading_determinants,
        'scope': 'finite matrix and exact length relations; no finite Bessel-shell witness',
    }
    (HERE / 'polygon_obstruction_audit.json').write_text(json.dumps(receipt, indent=2) + '\n')
    print('Passed: all sixteen repetitions, ten independent lengths, nine positive leading determinants.')


if __name__ == '__main__':
    main()
