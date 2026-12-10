"""Recompute every radius anchor in the original k<=20 certificate.

The saved decimal endpoints are treated as exact rationals for coverage
and geometric comparisons. All spectral quantities are recomputed using
the outward Decimal implementation in certification_interval.py.
"""
import json,time,hashlib
from pathlib import Path
from fractions import Fraction as F
from certification_interval import data,screen

BASE=Path(__file__).resolve().parent
p=BASE/'certification_cover_20.jsonl'
last={};counts=[0,0];minimum=None;begin=time.time()
for line in p.open():
    z=json.loads(line);j=z['j'];u,v,k,mu=(F(z[h]) for h in ['u','v','k','mu'])
    assert u==last.get(j,0) and 0<=u<v<1
    assert k*k*(1-v*v)>=4*j and 0<=mu<=u*k
    last[j]=v
    A=data(z['k']);B=data(z['mu'])
    if z['method']=='disk':
        assert A['D']-B['D']<j;counts[0]+=1
    else:
        assert z['method']=='phase'
        r=screen(z['k'],z['mu'],j)
        assert r['margin'].lo>0;counts[1]+=1
        minimum=r['margin'].lo if minimum is None else min(minimum,r['margin'].lo)
    if sum(counts)%100==0:print('checked',sum(counts),'seconds',time.time()-begin,flush=True)
assert set(last)==set(range(3,100))
for j,v in last.items():
    assert v*v>=1-F(j,100) or v>=F(8*j,8*j+9)
assert counts==[716,322]
print('PASS',dict(counts=counts,minmargin=str(minimum),seconds=time.time()-begin,
                   sha256=hashlib.sha256(p.read_bytes()).hexdigest()),flush=True)
