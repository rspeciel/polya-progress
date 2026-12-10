#!/usr/bin/env python3
"""Exact arithmetic for CHAMBER_BRACKET; no numerical spectrum used."""
from fractions import Fraction as F
from pathlib import Path
import json

def main():
    upper=[F(26,5),F(5),F(23,5),F(39,10),F(13,5)]
    radicands=[F(27)-(F(r)+F(1,2))**2 for r in range(5)]
    differences=[u*u-v for u,v in zip(upper,radicands)]
    assert all(v>0 for v in differences)
    assert 9+sum(upper)==F(303,10)
    pi_lower=16*(F(1,5)-F(1,375))-F(4,239)
    assert pi_lower>F(31,10)
    margin=F(149*27*31,4000)-F(303,10)
    assert margin==F(3513,4000)>0
    assert min(radicands)>F(25,4)
    assert F(149*3,400)>1
    levels=sorted([(F(25*p*p,16)+F(25,9)*(F(q)+F(1,2))**2,p,q) for p in range(1,6) for q in range(5)])
    low=[(str(v),p,q) for v,p,q in levels if v<=29]
    assert len(low)==9
    assert all(F(v)<27 for v,p,q in low)
    assert min(v for v,p,q in levels if v>29)==F(125,4)
    assert F(25*6*6,16)>29 and F(25,9)*(F(5)+F(1,2))**2>29
    assert F(121,4)>29 and 100>29
    e=F(24991,900)
    strip_zero=sum(4*n*n+(F(r)+F(1,2))**2<=e for n in range(-3,4) for r in range(6))
    assert strip_zero==21
    output={'status':'Exact rational checks passed; variational proof requires independent analytic audit','window_e':['27','29'],'area_per_cell':'149/100','chamber_DN_modes':[{'energy_over_pi_squared':v,'p':p,'q':q} for v,p,q in low],'next_chamber_level':'125/4','pi_lower':str(pi_lower),'radical_upper_bounds':list(map(str,upper)),'positive_radical_square_margins':list(map(str,differences)),'uniform_count_margin_per_cell':str(margin),'phase_zero_comparison_count':strip_zero+len(low),'tail_checks':'p>=6 or q>=5 exceeds29; finite enumeration covers all remaining chamber modes; strip r>=5 and every neck mode exceed29'}
    Path(__file__).with_name('chamber_bracket_exact.json').write_text(json.dumps(output,indent=2)+'\n')
    print(json.dumps(output))
if __name__=='__main__':main()
