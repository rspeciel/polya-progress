#!/usr/bin/env python3
"""Adaptive exact-rational radius cover using certified disk-root brackets.

For a<=r<=b and E_k(r)=4k/(1-r^2), monotonicity gives
N_Omega(E_k(r)) <= D(E_k(b))-D(a^2 E_k(a)).
Here D takes energy, not frequency. Each accepted box has this bound <k
for all 1<=k<=2000. Float arithmetic only proposes integer counts; every
proposed outer upper count and inner lower count is checked with exact
Fraction comparisons against the certified dyadic root brackets.
"""
from bisect import bisect_right
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import time
import numpy as np

HERE=Path(__file__).resolve().parent

def main():
    start=time.time()
    source=HERE/'certified_disk_screen_core.json'
    catalog=json.loads(source.read_text())
    cap=catalog['cap'];ranks=np.arange(1,cap+1)
    lo=[];hi=[]
    for root in catalog['root_brackets']:
        lo.extend([Fraction(root['lo'])**2]*root['multiplicity'])
        hi.extend([Fraction(root['hi'])**2]*root['multiplicity'])
    lo.sort();hi.sort()
    lof=np.array([float(x) for x in lo]);hif=np.array([float(x) for x in hi])
    pending=[(Fraction(0),Fraction(2,5),0)];accepted=[];unresolved=[];tested=0
    while pending:
        a,b,depth=pending.pop();tested+=1
        co=4/(1-b*b);ci=4*a*a/(1-a*a)
        # Approximate counts are proposals. Correct boundary indices using
        # exact rational inequalities before accepting any geometric box.
        oc=np.searchsorted(lof,float(co)*ranks,side='right')
        ic=np.searchsorted(hif,float(ci)*ranks,side='right')
        if np.all(oc-ic<ranks):
            outer=[];inner=[]
            for k,o,i in zip(range(1,cap+1),oc,ic):
                Eo=k*co;Ei=k*ci;o=int(o);i=int(i)
                while o<len(lo) and lo[o]<=Eo:o+=1
                while i>0 and hi[i-1]>Ei:i-=1
                assert o<len(lo) and lo[o]>Eo
                assert i==0 or hi[i-1]<=Ei
                outer.append(o);inner.append(i)
            if all(o-i<k for k,(o,i) in enumerate(zip(outer,inner),1)):
                accepted.append({'a':str(a),'b':str(b),'depth':depth,
                    'min_rank_minus_count_bound':min(k-o+i for k,(o,i) in enumerate(zip(outer,inner),1)),
                    'outer_upper_counts':outer,'inner_lower_counts':inner})
                continue
        if depth>=20:
            unresolved.append({'a':str(a),'b':str(b),'depth':depth,
                               'candidate_unscreened_ranks':(np.flatnonzero(oc-ic>=ranks)+1).tolist()})
            continue
        mid=(a+b)/2
        pending.extend([(mid,b,depth+1),(a,mid,depth+1)])
        if tested>100000:raise RuntimeError('excessive subdivision')
    allcells=sorted(accepted+unresolved,key=lambda row:Fraction(row['a']))
    assert Fraction(allcells[0]['a'])==0 and Fraction(allcells[-1]['b'])==Fraction(2,5)
    assert all(Fraction(x['b'])==Fraction(y['a']) for x,y in zip(allcells,allcells[1:]))
    result={'status':'complete certified radius cover' if not unresolved else 'partial certified radius cover',
            'radius_interval':['0','2/5'],'cap':cap,'accepted_boxes':accepted,'unresolved_boxes':unresolved,
            'total_boxes_tested':tested,'elapsed_seconds':time.time()-start,
            'root_catalog_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
            'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    (HERE/'certified_radius_cover.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k not in ('accepted_boxes','unresolved_boxes')}))
    print(json.dumps({'accepted_boxes':len(accepted),'unresolved_boxes':len(unresolved),
                      'first_unresolved':unresolved[:5]}))

if __name__=='__main__':main()
