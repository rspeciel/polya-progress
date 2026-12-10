"""Exact rational checks of the finite algebra used in the research note.

This is NOT a certificate of homogenization, infinite-series convergence,
or Pólya. Those analytic arguments are supplied in RESEARCH.md.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json

count = 0
vals = [F(1,7), F(1,3), F(1), F(3,2), F(4)]
for x,y,v in product(vals, repeat=3):
    fx,fy=1/(x*(x+v)),1/(y*(y+v))
    assert fx-fy == (y-x)*(x+y+v)/(x*y*(x+v)*(y+v))
    # The one-row positive shift identity, after replacing sum(a_ij) by x.
    assert ((x+v)*(y-x)/(y+v)-x*(y-x)/y
            == v*(y-x)**2/(y*(y+v)))
    count += 2

for delta in [F(-1,4),F(0),F(1,6),F(1,3),F(1,2),F(1)]:
    expr=(1+delta+F(9,8)*delta**2)/(1+2*delta)
    assert expr-F(7,8)==(3*delta-1)**2/(8*(1+2*delta))
    for v in vals:
        lhs=max(delta,F(0))+2*v/(1+v)
        rhs=(delta+v)/(1+v)**2
        assert lhs>=rhs
        count += 1
    count += 1

for x,y in product([F(1,9),F(1,2),F(1)], [F(1),F(3,2),F(3),F(9)]):
    z=x+y
    assert x*y<=z-1
    assert (y-x)**2/(x*y)>=(z-2)**2/(z-1)
    count += 2

# A finite Markov-style row verifies the positive decomposition exactly.
for x,v in product(vals, repeat=2):
    ys=[F(1,5),F(2,3),F(3),F(7)]
    weights=[x*F(1,10),x*F(2,10),x*F(3,10),x*F(4,10)]
    p=1-sum(a/y for a,y in zip(weights,ys))
    pv=1-sum(a/(y+v) for a,y in zip(weights,ys))
    rhs=v/(x+v)+x*x*p/(x+v)**2
    rhs+=v/(x+v)**2*sum(a*(y-x)**2/(y*(y+v)) for a,y in zip(weights,ys))
    assert pv==rhs
    count += 1

out={'status':'passed','exact_rational_checks':count,
     'scope':'finite algebra only; not an analytic proof certificate'}
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2))
print(json.dumps(out,indent=2))
