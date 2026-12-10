#!/usr/bin/env python3
"""Independently replay an Arb root-catalog screen without its owner code.

Completeness uses the Sturm/turning-point argument stated and independently
reviewed in RESULT.md. This script reconstructs its entire width-2 grid,
rechecks every sign at 160 bits, matches exactly one stored bracket per
sign change, and recomputes all rational threshold counts.
"""
import argparse
import bisect
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import time
from flint import arb, ctx

HERE=Path(__file__).resolve().parent
ctx.prec=160


def sign(m,x):
    val=arb(x).bessel_j(m)
    assert val>0 or val<0
    return 1 if val>0 else -1


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--group',choices=['core','wide'],default='core')
    args=p.parse_args()
    source=HERE.parents[1]/f'2026-10-14-eccentric-annuli-baseline/computations/certified_disk_screen_{args.group}.json'
    data=json.loads(source.read_text())
    started=time.time()
    T=data['frequency_cutoff']
    assert isinstance(T,int)
    by_order={m:[] for m in range(T)}
    for root in data['root_brackets']:
        by_order[root['m']].append(root)
    signs_checked=0
    lower=[];upper=[]
    for m,roots in by_order.items():
        x=2.0 if m==0 else (0.5 if m==1 else float(m-1))
        if x>=T:
            assert not roots
            continue
        endpoints=[x]
        while endpoints[-1]<T:
            endpoints.append(min(endpoints[-1]+2,float(T)))
        signs=[sign(m,t) for t in endpoints]
        signs_checked+=len(signs)
        assert signs[0]==1
        changes=[(a,b,sa,sb) for a,b,sa,sb in zip(endpoints[:-1],endpoints[1:],signs[:-1],signs[1:]) if sa!=sb]
        assert len(changes)==len(roots),(m,len(changes),len(roots))
        for n,((a,b,sa,sb),root) in enumerate(zip(changes,roots),1):
            lo,hi=root['lo'],root['hi']
            assert root['n']==n and root['multiplicity']==(1 if m==0 else 2)
            assert a<=lo<hi<=b
            assert sign(m,lo)==sa and sign(m,hi)==sb
            signs_checked+=2
            lower.extend([Fraction(lo)**2]*root['multiplicity'])
            upper.extend([Fraction(hi)**2]*root['multiplicity'])
    lower.sort();upper.sort()
    counts=[]
    for row in data['counts']:
        r=Fraction(row['r_exact']);cap=row['cap']
        assert 4*cap/(1-r*r)<T*T
        remaining=[];margin=cap
        for k in range(1,cap+1):
            E=4*k/(1-r*r)
            no_low=bisect.bisect_right(upper,E);no_high=bisect.bisect_right(lower,E)
            ni_low=bisect.bisect_right(upper,r*r*E);ni_high=bisect.bisect_right(lower,r*r*E)
            assert no_low==no_high and ni_low==ni_high
            bound=no_high-ni_low
            margin=min(margin,k-bound)
            if bound>=k:
                remaining.append({'k':k,'disk_upper_count':bound,'needed_negative_index':bound-k+1})
        assert remaining==row['unscreened_ranks']
        assert margin==row['minimum_rank_minus_upper_count']
        assert cap-len(remaining)==row['screened_ranks']
        counts.append({'r_exact':row['r_exact'],'cap':cap,'screened_ranks':cap-len(remaining),
                       'unscreened_ranks':len(remaining),'minimum_rank_margin':margin})
    receipt={'source':str(source),'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
             'precision_bits':ctx.prec,'all_endpoint_and_bracket_signs_checked':signs_checked,
             'root_brackets_checked':len(data['root_brackets']),'counts':counts,
             'status':'all reconstructed Sturm-grid signs, root brackets, and exact rational counts agree',
             'elapsed_seconds':time.time()-started}
    (HERE/f'data/disk_screen_replay_{args.group}.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt,indent=2))


if __name__=='__main__':
    main()
