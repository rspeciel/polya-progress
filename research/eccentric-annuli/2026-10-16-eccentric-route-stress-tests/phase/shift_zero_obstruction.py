#!/usr/bin/env python3
"""Certify that the minimum integer-shift distance need not occur at zero.

At the residual exact-rank shell j=80,r=49/50, k=sqrt(800000/99),
this proves D_0>615 but D_1<196. It refutes only the proposed simplification
inf_l D_l >= D_0; it is not a counterexample to Polya or retained phases.
Requires the adjacent residual_band_certificate.py for interval Bessel data.
"""
import json
from pathlib import Path
from residual_band_certificate import iv,data,require

def replay(precision):
    iv.dps=precision;k=iv.sqrt(iv.mpf(800000)/99);mu=k*49/50
    a,b=data(k,150),data(mu,150)
    selfnorm=sum(ar*ar+ai*ai for ar,ai in a['a'].values())
    selfnorm+=sum(br*br+bi*bi for br,bi in b['a'].values())
    tails=a['l1tail']+b['l1tail'];dist=[]
    for ell in (0,1):
        cross=iv.mpf(0)
        for n,(ar,ai) in a['a'].items():
            if n-ell in b['a']:
                br,bi=b['a'][n-ell];cross+=ar*br+ai*bi
        dist.append(selfnorm-2*cross)
    # Missing self norms are nonnegative and at most 2*(qa+qb);
    # missing cross contribution has magnitude at most 4*(qa+qb).
    require(dist[0]-4*tails>615,'D0 lower bound failed.')
    require(dist[1]+6*tails<196,'D1 upper bound failed.')
    return dict(status='Interval-certified obstruction to shift-zero minimization only.',
                j=80,r='49/50',k='sqrt(800000/99)',mu='(49/50)*sqrt(800000/99)',
                D0_strict_lower_bound=615,D1_strict_upper_bound=196,
                angular_cutoffs=[150,150],each_l1_tail_strict_upper_bound='1/10^25',
                conclusion='inf_l D_l <= D_1 < 196 < 615 < D_0')

def main():
    a,b=replay(180),replay(240);require(a==b,'Precision replays disagree.')
    a['replayed_decimal_precisions']=[180,240]
    Path(__file__).with_suffix('.json').write_text(json.dumps(a,indent=2))
    print(json.dumps(a,indent=2))

if __name__=='__main__':main()
