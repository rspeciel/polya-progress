#!/usr/bin/env python3
"""Exact decimal geometry checks and an independent floating screen replay.

The geometry test uses Fraction, interpreting each JSON decimal literally.
The count replay uses the same saved floating Bessel roots, so it does not
constitute independent spectral certification.
"""
import argparse
import json
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.special import jn_zeros, jv


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--data',type=Path,default=Path(__file__).parent)
    args=parser.parse_args()
    here=args.data
    main=json.loads((here/'candidate_configurations.json').read_text(),parse_float=Fraction)
    extra=json.loads((here/'hex_supplement.json').read_text(),parse_float=Fraction)
    rows=main['configurations']+extra
    high_perimeter=0
    for row in rows:
        centers=row['centers'];radii=row['radii']
        assert len(centers)==len(radii)
        for center,radius in zip(centers,radii):
            assert 0<radius<1
            assert sum(x*x for x in center)<(1-radius)**2
        for i in range(len(radii)):
            for j in range(i):
                assert sum((x-y)**2 for x,y in zip(centers[i],centers[j]))>(radii[i]+radii[j])**2
        assert sum(r*r for r in radii)<1
        high_perimeter+=sum(radii)>1
    roots=np.array(json.loads((here/'disk_spectrum.json').read_text()))
    assert np.all(roots[1:]>=roots[:-1])
    # Recover complete angular/radial coverage independently with a deliberately
    # larger order and radial cutoff than discovery used.
    regenerated=[]
    maximum_residual=0
    for m in range(90):
        z=jn_zeros(m,40)
        z=z[z*z<=6000]
        maximum_residual=max(maximum_residual,float(np.max(np.abs(jv(m,z)))) if len(z) else 0)
        for x in z: regenerated.extend([float(x*x)]*(1 if m==0 else 2))
    regenerated=np.sort(regenerated)
    assert np.array_equal(roots,regenerated)
    energies=np.unique(roots)*(1+1e-11)
    outer=np.searchsorted(roots,energies,side='right')
    max_discrepancy=0
    for row in rows:
        radii=np.array(list(map(float,row['radii'])))
        # Formula via individual deficits, independently of maxcount-Weyl.
        deficit_outer=energies/4-outer
        individual=np.zeros(len(energies))
        for radius in radii:
            scaled=radius*radius*energies
            individual+=scaled/4-np.searchsorted(roots,scaled,side='right')
        h=individual-deficit_outer
        expected=float(row['max_screen_H'])
        discrepancy=abs(float(h.max())-expected)
        max_discrepancy=max(max_discrepancy,discrepancy)
        assert discrepancy<2e-11
        for seed in row['screen_candidates']:
            e=float(seed['energy'])
            nc=int(np.searchsorted(roots,e,side='right'))
            holes=sum(int(np.searchsorted(roots,float(r)**2*e,side='right')) for r in row['radii'])
            assert nc-holes==seed['max_count']
            assert nc==seed['outer_count']
            assert holes==seed['hole_counts']
            assert float(seed['H'])>0
    receipt=dict(status='all checks passed; Bessel spectra remain floating diagnostics',
        exact_decimal_geometries=len(rows),exact_high_perimeter_geometries=high_perimeter,
        disk_eigenvalues=len(roots),outer_jumps=len(energies),
        enlarged_spectrum_orders=90,enlarged_radial_zeros=40,
        bessel_zero_max_residual=maximum_residual,
        screen_formula_max_discrepancy=max_discrepancy)
    (here/'verification.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt,indent=2))


if __name__=='__main__': main()
