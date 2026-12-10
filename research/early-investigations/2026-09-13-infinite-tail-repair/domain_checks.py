"""Exact checks on actual planar domains used in the report.
Run with Python standard library: python3 -B domain_checks.py
The square-plus-disks example refutes an auxiliary area bridge, NOT Polya.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json


def square_data(R):
    modes=[(p,q) for p in range(1,R+1) for q in range(1,R+1) if p*p+q*q<=R*R]
    M=len(modes); n=M//4; m=M+n
    S=F(sum(p*p+q*q for p,q in modes),R*R)
    # pi < 22/7, j_01^2 < 6; the latter is independently checked below.
    area_factor=(F(22,7)*R*R+6*n)/(4*m*m) if m else F(0)
    # area_factor * (S + sqrt(S^2+n^2)) < 1, checked by squaring
    # only after proving that the other side is positive.
    rhs=1/area_factor-S if m else F(0)
    margin=rhs*rhs-(S*S+n*n) if rhs>0 else F(-1)
    return {'R':R,'M':M,'n_disks':n,'m':m,'S_square':str(S),
            'area_factor_upper':str(area_factor),'positive_rhs':rhs>0,
            'squared_margin_exact':str(margin),'auxiliary_bridge_strictly_refuted':rhs>0 and margin>0,
            'complete_square_modes':[list(v) for v in modes]}


def bessel_check():
    # J_0(sqrt(6)) = sum (-1)^k (3/2)^k/(k!)^2.
    # From k=1 onward term magnitudes decrease. An even truncation is an
    # upper bound; negativity and J_0(0)>0 imply a first positive zero <sqrt(6).
    term=F(1); total=term; partial=[]
    for k in range(1,9):
        term*=F(-3,2*k*k); total+=term; partial.append(str(total))
    assert total<0
    return {'argument_squared':6,'even_truncation_order':8,'upper_bound':str(total),
            'j01_squared_less_than_6':True,'partial_sums':partial}


def square_overlap():
    # The normalized 1-D mode is sqrt(2) sin(n*pi*x).
    # Its fourth integral is 3/2; distinct squared-mode overlap is 1.
    diagonal=F(3,2)**2; off=F(3,2)
    result=diagonal+2*off
    assert result==F(21,4)
    assert result>F(5,4)*F(22,7)
    return {'m':3,'eigenvalues_over_pi_squared':[2,5,5],
            'rho_u11_squared_integral':str(result),'E_over_4pi_upper':str(F(5,4)*F(22,7)),
            'shortcut_cap_refuted_exactly':True}


def rank_530_certificate():
    """The exact, human-readable certificate in Proposition 2.1."""
    row_lengths=[isqrt(24*24-p*p) for p in range(1,24)]
    count=sum(row_lengths)
    raw_sum=sum(p*p*q+q*(q+1)*(2*q+1)//6
                for p,q in enumerate(row_lengths,1))
    assert count==424 and raw_sum==123014
    S=F(raw_sum,576); n=106; m=count+n
    root_margin=F(239)**2-S*S-n*n
    factor=(F(22,7)*576+6*n)/(4*m*m)
    bound=factor*(S+239)
    gap=F(99,100)-bound
    polya_lower=(576*3+106*4)/F(4*m)
    assert root_margin==F(22774391,82944)>0
    assert factor==F(4281,1966300)
    assert bound==F(185993753,188764800)<F(99,100)
    assert gap==F(883399,188764800)>0
    assert polya_lower==F(269,265)>1
    return {'R':24,'row_lengths':row_lengths,'raw_frequency_sum':raw_sum,
            'm':m,'square_rank':count,'disk_count':n,'S_square':str(S),
            'root_upper':239,'squared_root_margin':str(root_margin),
            'area_factor_strict_upper':str(factor),
            'auxiliary_ratio_strict_upper':str(bound),
            'gap_below_99_over_100':str(gap),
            'actual_polya_ratio_strict_lower':str(polya_lower),
            'all_assertions_passed':True}

if __name__=='__main__':
    runs=[square_data(R) for R in [4,8,12,16,24,32,48,64]]
    result={'rank_530_certificate':rank_530_certificate(),'bessel':bessel_check(),'square_three_mode_overlap':square_overlap(),'mixed_domains':runs,
            'scope':'Exact algebra and counting; not a Polya counterexample.'}
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2))
    print(result['bessel'])
    for r in runs: print({k:v for k,v in r.items() if k!='complete_square_modes'})
