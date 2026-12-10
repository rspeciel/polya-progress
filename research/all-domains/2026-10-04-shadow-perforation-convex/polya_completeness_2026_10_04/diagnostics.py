#!/usr/bin/env python3
"""Exploratory sweeps. The disk Bessel computations are NOT certificates."""
from __future__ import annotations
import json
from fractions import Fraction as Q
from pathlib import Path
from scipy.special import jn_zeros
from certify_shadow_counterexample import square_count_sum

ROOT=Path(__file__).parent


def main() -> None:
    family=[]
    beta=Q(579,100)-16/Q(579,100)
    for L in [20,30,40,50,75,100,150,200,300,500,1000]:
        K,T=square_count_sum(L);S=Q(T,L*L)
        R=Q(22,7)*L*L-2*K-2*Q(K*K)/(4*S-K)
        best=None
        for den in [10,15,20,25,30]:
            n=K//den
            B=2*(K+n)-2*Q((K+n)**2)/(4*S+3*n-K)
            margin=B-R-n*beta
            if best is None or margin>best[0]:best=(margin,n,den)
        margin,n,den=best
        family.append({'L':L,'square_rank':K,'disks':n,'rank':K+n,'divisor':den,
                       'margin_num':margin.numerator,'margin_den':margin.denominator,
                       'margin_decimal_informational':float(margin)})
    (ROOT/'square_disk_sweep.json').write_text(json.dumps(family,indent=2)+'\n')
    modes=[]
    for m in range(81):
        for z in jn_zeros(m,40):
            if z<=80:
                modes.append((float(z*z),1 if m==0 else 2,float(16*(m+1)/z**4),m))
    modes.sort();K=0;S=0.;C=0.;cuts=[]
    for energy,d,c,m in modes:
        K+=d;S+=d*energy;C+=c
        r=S/(K*energy);tail=energy*(1-C);den=2*S/energy-K
        cuts.append({'rank':K,'r':r,'radius_squared':energy,'last_angular_order':m,
                     'tail_at_E_1':tail,'linear_denominator':den,
                     'gamma_ratio':(tail/den if den>0 else None)})
    relevant=[row for row in cuts if row['gamma_ratio'] is not None]
    out={'status':'floating-point diagnostic, no interval root certification',
         'parameters':{'max_order':80,'zeros_per_order':40,'root_cutoff':80},
         'number_of_cuts':len(cuts),'max_rank':K,
         'minimum_gamma':min(relevant,key=lambda z:z['gamma_ratio']), 'cuts':cuts}
    (ROOT/'disk_shadow_sweep.json').write_text(json.dumps(out,indent=2)+'\n')
    print('Wrote exact square/disk arithmetic sweep for',len(family),'square sizes.')
    print('Disk diagnostic cuts:',len(cuts),'max rank:',K)
    print('Minimum disk diagnostic gamma:',out['minimum_gamma']['gamma_ratio'])

if __name__=='__main__':main()
