#!/usr/bin/env python3
"""Independent rational receipt for the single fixed disk certificate.

The K-integral, operator, norm and spectral arguments are analytic in AUDIT.md.
This checks only the finite J-series arithmetic and rational comparison gaps.
"""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import hashlib
import json


def j0_partial(last):
    return sum((-1)**m*F(9,16)**m/factorial(m)**2 for m in range(last+1))


def j1_partial(last):
    return F(3,4)*sum((-1)**m*F(9,16)**m/(factorial(m)*factorial(m+1))
                       for m in range(last+1))


def main():
    j0lo,j0hi=j0_partial(3),j0_partial(4)
    j1lo,j1hi=j1_partial(3),j1_partial(2)
    assert (j0lo,j0hi)==(F(8383,16384),F(2146777,4194304))
    assert (j1lo,j1hi)==(F(146253,262144),F(2289,4096))
    rlo,rhi=j1lo/j0hi,j1hi/j0lo
    assert F(13,12)<rlo<rhi<F(35,32)
    lower=F(1+F(32,35)**2,1)/(1+F(9,4))
    threshold=F(2251,1000)
    assert lower==F(8996,15925)
    assert lower-threshold/4==F(421,196000)>0
    assert F(9,4)<threshold<4*lower<F(13,4)
    assert F(5)<F(9,4)**2
    assert F(105,64)<2
    result={
        'J0_partial_bounds':[str(j0lo),str(j0hi)],
        'J1_partial_bounds':[str(j1lo),str(j1hi)],
        'ratio_enclosures':[str(rlo),str(rhi)],
        'ratio_lower_cross_gap':str(12*j1lo-13*j0hi),
        'ratio_upper_cross_gap':str(35*j0lo-32*j1hi),
        'strict_interior_mass_lower':str(lower),
        'energy':str(threshold),
        'strict_eigenvalue_gap':str(threshold-F(9,4)),
        'strict_mass_budget_gap':str(lower-threshold/4),
        'negative_inverse_interval':[str(F(9,4)),str(4*lower)],
        'negative_interval_length':str(4*lower-F(9,4)),
        'scope':'finite rational arithmetic only; no numeric K evaluation or root solving',
        'source_sha256':hashlib.sha256(Path(
            'research/early-investigations/2026-09-19-unattended-campaign/cycles/009-poisson-barrier/RESULT.md').read_bytes()).hexdigest()
    }
    print(json.dumps(result,indent=2))


if __name__=='__main__': main()
