#!/usr/bin/env python3
"""Independent square-density checks using 80 terms and generated cycle orders.

No constructor code is imported. Quadratic gap actions are generated from
all 24 vertex-label orders. Powers are propagated in factorial-weighted
coefficients, rather than the constructor's ordinary polynomial coefficients.
The constructor program is replayed separately for receipt comparison.
"""
from fractions import Fraction as F
from itertools import permutations
from math import factorial, comb
from collections import Counter
from pathlib import Path
import hashlib
import json
import subprocess
import sys

ORDER=80


def actions():
    coords=[(0,0,0),(1,0,0),(1,1,0),(1,1,1)]
    result=Counter()
    for p in permutations(range(4)):
        q=Counter()
        for a,b in zip(p,p[1:]+p[:1]):
            v=[coords[a][j]-coords[b][j] for j in range(3)]
            for i in range(3):
                for j in range(3):
                    power=[0,0,0]
                    power[i]+=1; power[j]+=1
                    q[tuple(power)]+=v[i]*v[j]
        result[tuple(sorted((a,b) for a,b in q.items() if b))]+=1
    assert sorted(result.values())==[8,8,8]
    return result


def moments_four(cycles):
    weighted=[{(0,0,0):1} for _ in cycles]
    out=[]
    for k in range(ORDER+1):
        out.append(F(sum(mult*sum(poly.values())
                         for mult,poly in zip(cycles.values(),weighted)),factorial(2*k+4)))
        if k==ORDER: break
        following=[]
        for quadratic,poly in zip(cycles,weighted):
            new=Counter()
            for alpha,coefficient in poly.items():
                for beta,q in quadratic:
                    gamma=tuple(alpha[j]+beta[j] for j in range(3))
                    factor=q
                    for j in range(3):
                        for v in range(alpha[j]+1,gamma[j]+1): factor*=v
                    new[gamma]+=coefficient*factor
            following.append(new)
        weighted=following
    return out


def atan_interval(q,n):
    total=F(0)
    for k in range(n): total+=F((-1)**k,(2*k+1)*q**(2*k+1))
    other=total+F((-1)**n,(2*n+1)*q**(2*n+1))
    return min(total,other),max(total,other)


def enclosure(n,mu,E,max_action,pi):
    coeff=[sum(F(comb(k,j))*mu[j]*mu[k-j] for j in range(k+1))
           for k in range(ORDER+1)]
    total=sum((-1)**k*coeff[k]*F(E**(k+n),factorial(k)*factorial(k+n))
              for k in range(ORDER+1))
    first=ORDER+1
    lead=F(E**n*(max_action*E)**first,factorial(first)*factorial(first+n))
    ratio=F(max_action*E,(first+1)*(first+n+1))
    assert 0<ratio<1
    remainder=lead/(1-ratio)
    assert total-remainder>0
    divisor=4 if n==2 else 1
    return ((total-remainder)/(divisor*pi[1]**n),
            (total+remainder)/(divisor*pi[0]**n),remainder)


def main():
    source=Path('research/early-investigations/2026-09-19-unattended-campaign/cycles/008-brownian-loops')
    saved=json.loads((source/'inverse_square_exact.json').read_text())
    cycles=actions()
    mu4=moments_four(cycles)
    mu2=[F(2,(2*k+1)*(2*k+2)) for k in range(ORDER+1)]
    assert mu4==[F(s) for s in saved['one_dimensional_moments_n4'][:ORDER+1]]
    assert mu2==[F(s) for s in saved['one_dimensional_moments_n2'][:ORDER+1]]
    x=atan_interval(5,10); y=atan_interval(239,5)
    pi=(16*x[0]-4*y[1],16*x[1]-4*y[0])
    assert F(31415926535,10**10)<pi[0]<pi[1]<F(31415926536,10**10)
    checks=[]
    for record in saved['evaluations']:
        E=int(record['energy'])
        g2=enclosure(2,mu2,E,2,pi)
        g4=enclosure(4,mu4,E,8,pi)
        if E==20:
            assert g4[1]<1
            assert 2*pi[1]**2<20<5*pi[0]**2
        lower=g2[0]-g4[1]; upper=g2[1]-g4[0]
        assert lower>0
        oldlo,oldhi=map(F,record['j2_density_bounds'])
        assert lower<=oldlo<=oldhi<=upper
        # Human-readable rational intervals are wider than the exact bounds.
        scale=10**9
        readable_lower=F((lower*scale).numerator//(lower*scale).denominator,scale)
        readable_upper=F(-((-upper*scale).numerator//(-upper*scale).denominator),scale)
        assert readable_lower<=lower<=upper<=readable_upper
        g4_readable_lower=F((g4[0]*scale).numerator//(g4[0]*scale).denominator,scale)
        g4_readable_upper=F(-((-g4[1]*scale).numerator//(-g4[1]*scale).denominator),scale)
        assert g4_readable_lower<=g4[0]<=g4[1]<=g4_readable_upper
        checks.append({'E':E,'rigorous_rational_lower':str(readable_lower),
                       'rigorous_rational_upper':str(readable_upper),
                       'g4_rigorous_rational_bounds':[str(g4_readable_lower),str(g4_readable_upper)],
                       'g4_upper_below_square_count_one':g4[1]<1 if E==20 else None,
                       'absolute_series_remainder_n2':str(g2[2]),
                       'absolute_series_remainder_n4':str(g4[2]),
                       'constructor_narrow_interval_contained':True})
    replay=json.loads(subprocess.check_output(
        [sys.executable,'-B',str(source/'check_inverse_square.py')],text=True))
    assert replay==saved
    receipt={'method':'all 24 label orders; factorial-weighted powers; 80-term independent enclosures',
             'generated_actions':[{str(k):v for k,v in q} for q in cycles],
             'action_multiplicities':list(cycles.values()),
             'all_moments_through_80_match':True,
             'independent_pi_bounds':[str(pi[0]),str(pi[1])],
             'evaluations':checks,'constructor_full_receipt_replayed':True,
             'source_sha256':{name:hashlib.sha256((source/name).read_bytes()).hexdigest()
               for name in ['CONSTRUCTION.md','check_inverse_square.py','inverse_square_exact.json','LIMIT_TRANSFER.md']}}
    print(json.dumps(receipt,indent=2))


if __name__=='__main__': main()
