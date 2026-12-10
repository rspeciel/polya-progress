#!/usr/bin/env python3
"""Independent high-precision diagnostic and exact pointwise upper enclosure.

The exact enclosure proves an obstruction at ONE point for a stronger fixed-
witness rho. It does not certify any proposed rho uniformly in (q,s).
"""
from decimal import Decimal, getcontext
from fractions import Fraction as F
import hashlib
import json
from math import isqrt
from pathlib import Path

getcontext().prec = 85
ROOT = Path(__file__).resolve().parents[4]
data_bytes = (ROOT/"research/all-domains/2026-09-11-proof-synthesis/data/polya_multishift_data.json").read_bytes()
data = json.loads(data_bytes)
D = data["data_denominator"]
rows = data["values"]
mu = data["mu"]
shifts = [F(t,16) for t in data["shifts_numerators_over_16"]]

def dec(x):
    return Decimal(x.numerator)/Decimal(x.denominator) if isinstance(x,F) else Decimal(x)

def spline(row, r):
    n = len(row)-1
    if r*40 >= n:
        return type(r)(row[-1])/D
    i = int(r*40)
    return (row[i]+(row[i+1]-row[i])*(40*r-i))/D

def residual(q,s):
    value = spline(rows[0],q)+spline(mu,s)*(q*q-s*s)-1
    for row,t in zip(rows[1:],shifts):
        t=dec(t)
        a=(s*s+t).sqrt()
        h=lambda r:r*(r*r+t)*spline(row,r)
        value += (h(q+a)+h(abs(q-a)))/(2*q*(s*s+t))
    return value

# The grid minimum lies on the tau=0 kernel knot q+s=65/40.
lo,hi=dec(F(4,5)),dec(F(161,200))
phi=(Decimal(5).sqrt()-1)/2
c,d=hi-phi*(hi-lo),lo+phi*(hi-lo)
fc,fd=residual(c,Decimal('1.625')-c),residual(d,Decimal('1.625')-d)
for _ in range(230):
    if fc<fd:
        hi,d,fd=d,c,fc
        c=hi-phi*(hi-lo)
        fc=residual(c,Decimal('1.625')-c)
    else:
        lo,c,fc=c,d,fd
        d=lo+phi*(hi-lo)
        fd=residual(d,Decimal('1.625')-d)
q=(lo+hi)/2
s=Decimal('1.625')-q

# Rational one-point enclosure, entirely integer/Fraction arithmetic.
pq,ps=F(8029,10000),F(8221,10000)
root_scale=10**35

def spline_range(row,lo,hi):
    values=[spline(row,lo),spline(row,hi)]
    for i in range(int(40*lo)+1,min(int(40*hi)+1,len(row))):
        values.append(F(row[i],D))
    return min(values),max(values)

def h_bounds(row,t,lo,hi):
    wl,wu=spline_range(row,lo,hi)
    return lo*(lo*lo+t)*wl,hi*(hi*hi+t)*wu

lower=upper=spline(rows[0],pq)+spline(mu,ps)*(pq*pq-ps*ps)-1
for row,t in zip(rows[1:],shifts):
    a2=ps*ps+t
    scaled_floor=isqrt(a2.numerator*root_scale**2//a2.denominator)
    al,au=F(scaled_floor,root_scale),F(scaled_floor+1,root_scale)
    assert al*al<=a2<=au*au
    plus=(pq+al,pq+au)
    dl,du=pq-au,pq-al
    minus=(max(F(0),dl,-du),max(abs(dl),abs(du)))
    hl,hu=h_bounds(row,t,*plus)
    ml,muu=h_bounds(row,t,*minus)
    lower+=(hl+ml)/(2*pq*a2)
    upper+=(hu+muu)/(2*pq*a2)
rejected_rho=F(499861,500000) # 0.999722
assert 1+upper<rejected_rho
result={
    "input_sha256":hashlib.sha256(data_bytes).hexdigest(),
    "diagnostic_only_knot_line_minimum":{
        "q":str(q),"s":str(s),"R":str(residual(q,s)),"rho_limit":str(1+residual(q,s)),
        "scope":"Decimal local minimization on q+s=65/40; not a global certificate"},
    "exact_pointwise_obstruction":{
        "q":str(pq),"s":str(ps),"R_lower":str(lower),"R_upper":str(upper),
        "R_lower_decimal_display":str(dec(lower)),"R_upper_decimal_display":str(dec(upper)),
        "rejected_rho":str(rejected_rho),"strict_upper_comparison":bool(1+upper<rejected_rho),
        "scope":"Exact rational one-point obstruction to rho=0.999722 or larger for this unchanged witness, not a domain counterexample"}}
output=json.dumps(result,indent=2)+"\n"
(Path(__file__).resolve().parent/"limiting_point.json").write_text(output)
print(json.dumps({"minimum":result["diagnostic_only_knot_line_minimum"],"pointwise_obstruction_rho":str(rejected_rho),"pointwise_R_upper":str(dec(upper))},indent=2))
