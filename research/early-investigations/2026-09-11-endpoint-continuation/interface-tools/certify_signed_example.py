#!/usr/bin/env python3
"""Exact rational interval certificate for one asymmetric 3-rectangle chain.

Uses dyadic outward rounding after every arithmetic operation. pi comes from
Machin's identity and alternating arctangent series; square roots from integer
square roots; trigonometric functions from Taylor's theorem with |f^(n)|<=1;
positive exponentials from a positive Taylor series with a geometric tail.
Every sign used for the certificate is decided by Fraction/integer arithmetic.
Floating conversions occur only in optional display fields.

This certifies the finite signed matrix used in RESULT.md. The written trace,
tail and variational proofs are separate required inputs, not checked by Python.
No numerical library or eigensolver is imported. Writes only signed_certificate.json.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache
import json
from math import factorial, isqrt
from pathlib import Path

BITS = 220
SCALE = 1 << BITS


def floor_grid(q):
    q = F(q)
    return F((q.numerator*SCALE)//q.denominator, SCALE)


def ceil_grid(q):
    q = F(q)
    return F(-((-q.numerator*SCALE)//q.denominator), SCALE)


@dataclass(frozen=True)
class Interval:
    lo: F
    hi: F | None = None

    def __post_init__(self):
        hi = self.lo if self.hi is None else self.hi
        assert self.lo <= hi
        object.__setattr__(self, 'lo', floor_grid(self.lo))
        object.__setattr__(self, 'hi', ceil_grid(hi))

    def __add__(self, other):
        other = lift(other)
        return Interval(self.lo+other.lo, self.hi+other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self+-lift(other)

    def __rsub__(self, other):
        return lift(other)+-self

    def __mul__(self, other):
        other = lift(other)
        products = [a*b for a in (self.lo,self.hi) for b in (other.lo,other.hi)]
        return Interval(min(products),max(products))

    __rmul__ = __mul__

    def reciprocal(self):
        assert self.lo > 0 or self.hi < 0, ('division interval includes zero',self)
        return Interval(1/self.hi,1/self.lo)

    def __truediv__(self, other):
        return self*lift(other).reciprocal()

    def __rtruediv__(self, other):
        return lift(other)*self.reciprocal()

    def sqrt(self):
        assert self.lo >= 0
        a = isqrt((self.lo.numerator*SCALE*SCALE)//self.lo.denominator)
        b = isqrt((self.hi.numerator*SCALE*SCALE)//self.hi.denominator)+1
        return Interval(F(a,SCALE),F(b,SCALE))

    def record(self):
        return {'lower_exact':str(self.lo),'upper_exact':str(self.hi),
                'midpoint_display':float((self.lo+self.hi)/2)}


def lift(x):
    return x if isinstance(x,Interval) else Interval(F(x))


def arctan_bounds(x,n):
    assert 0 < x < 1
    s = sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))
    t = s+(-1)**n*x**(2*n+1)/(2*n+1)
    return Interval(min(s,t),max(s,t))


PI = 16*arctan_bounds(F(1,5),64)-4*arctan_bounds(F(1,239),24)
assert PI.lo > 3 and PI.hi < F(22,7)


@lru_cache(maxsize=None)
def sincos_pi(factor):
    x = PI*factor
    x2 = x*x
    sin_term, cos_term = x, lift(1)
    sin_sum, cos_sum = sin_term, cos_term
    for j in range(1,80):
        sin_term = -sin_term*x2/((2*j)*(2*j+1))
        cos_term = -cos_term*x2/((2*j-1)*(2*j))
        sin_sum += sin_term
        cos_sum += cos_term
    # Both polynomials are the Taylor polynomial through degree159; cos159=0.
    bound = max(abs(x.lo),abs(x.hi))**160/F(factorial(160))
    return sin_sum+Interval(-bound,bound),cos_sum+Interval(-bound,bound)


def sincos(x):
    x2=x*x
    sin_term,cos_term=x,lift(1)
    sin_sum,cos_sum=sin_term,cos_term
    for j in range(1,80):
        sin_term=-sin_term*x2/((2*j)*(2*j+1))
        cos_term=-cos_term*x2/((2*j-1)*(2*j))
        sin_sum+=sin_term
        cos_sum+=cos_term
    bound=max(abs(x.lo),abs(x.hi))**160/F(factorial(160))
    return sin_sum+Interval(-bound,bound),cos_sum+Interval(-bound,bound)


def exp_positive(x):
    assert x.lo >= 0 and x.hi < 10
    term,total=lift(1),lift(1)
    for j in range(1,101):
        term=term*x/j
        total+=term
    tail=x.hi**101/F(factorial(101))/(1-x.hi/102)
    return total+Interval(0,tail)


def trig_block(ell,width,mode,energy):
    diff=energy-F(mode*mode)/width**2
    assert diff >= 0, 'Only retained propagating/threshold modes in this example'
    if diff==0:
        return 1/(PI*ell),lift(0),2/(PI*ell)
    p=lift(diff).sqrt()
    s,c=sincos(PI*ell*p)
    sh,ch=sincos(PI*ell*p/2)
    return p*c/s,-p*sh/ch,p*ch/sh


def tail_cap(ell,width,mode,energy,terminal):
    k=lift(F(mode*mode)/width**2-energy).sqrt()
    x=PI*ell*k if terminal else PI*ell*k/2
    ex=exp_positive(2*x)
    tanh=(ex-1)/(ex+1)
    return k/tanh if terminal else k*tanh


@lru_cache(maxsize=None)
def sine_inner(w1,b1,m,w2,b2,n,lower,upper):
    def integral_cos(freq,phase):
        if freq==0:
            return (upper-lower)*sincos_pi(phase)[1]
        return (sincos_pi(freq*upper+phase)[0]-sincos_pi(freq*lower+phase)[0])/(PI*freq)
    a,b=F(m)/w1,F(n)/w2
    return (integral_cos(a-b,-a*b1+b*b2)-integral_cos(a+b,-a*b1-b*b2))/lift(w1*w2).sqrt()


def certify():
    lengths=[F(1,4),F(1,2),F(1,4)]
    widths=[F(1),F(1,2),F(1)]
    bottoms=[F(0),F(1,8),F(3,8)]
    energy=F(9)
    cutoffs=[3,1,3]
    overlaps=[(F(1,8),F(5,8)),(F(3,8),F(5,8))]
    caps=[tail_cap(lengths[j],widths[j],cutoffs[j]+1,energy,j!=1) for j in range(3)]
    edgeweights=[caps[0]+caps[1],caps[1]+caps[2]]
    invsqrt2=1/lift(2).sqrt()
    features=[]
    for j in range(3):
        for mode in range(1,cutoffs[j]+1):
            d,sym,anti=trig_block(lengths[j],widths[j],mode,energy)
            if j!=1:
                options=[('terminal',d,{0 if j==0 else 1:lift(1)})]
            else:
                options=[('symmetric',sym,{0:invsqrt2,1:invsqrt2}),
                         ('antisymmetric',anti,{0:invsqrt2,1:-invsqrt2})]
            for kind,val,coeff in options:
                correction=val-caps[j]
                assert correction.lo>0 or correction.hi<0
                sign=1 if correction.lo>0 else -1
                features.append({'piece':j,'mode':mode,'kind':kind,'sign':sign,
                                 'weight':(sign*correction).sqrt(),'coefficients':coeff})
    assert [f['sign'] for f in features]==[-1,-1,-1,1,-1,-1,-1,-1]
    gram=[]
    for left in features:
        row=[]
        for right in features:
            j,k=left['piece'],right['piece']
            value=lift(0)
            for edge in set(left['coefficients']) & set(right['coefficients']):
                lo,hi=overlaps[edge]
                value+=left['coefficients'][edge]*right['coefficients'][edge]/edgeweights[edge]*sine_inner(
                    widths[j],bottoms[j],left['mode'],widths[k],bottoms[k],right['mode'],lo,hi)
            row.append(left['weight']*right['weight']*value)
        gram.append(row)
    matrix=[[entry+(features[i]['sign'] if i==j else 0) for j,entry in enumerate(row)]
            for i,row in enumerate(gram)]
    # Interval Schur elimination is rigorous for every entry choice consistent
    # with the actual symmetric matrix. Shared-entry dependencies only widen boxes.
    schur=[list(row) for row in matrix]
    pivots=[]
    for k in range(8):
        pivot=schur[k][k]
        assert pivot.lo>0 or pivot.hi<0, ('uncertified pivot',k,pivot)
        pivots.append(pivot)
        for i in range(k+1,8):
            for j in range(i,8):
                value=schur[i][j]-schur[i][k]*schur[j][k]/pivot
                schur[i][j]=schur[j][i]=value
    signs=[1 if pivot.lo>0 else -1 for pivot in pivots]
    assert signs==[-1,-1,-1,1,-1,-1,-1,-1]
    assert sum(s>0 for s in signs)==1
    # Exact separated count: first outer level17>9; middle first8<9<20second.
    assert 16+1>energy and 8<energy<20
    area=sum(l*w for l,w in zip(lengths,widths))
    assert area==F(3,4)
    return {'status':'exact rational interval inertia certificate passed',
            'arithmetic':'outward dyadic Fraction intervals; integer sqrt; rigorous series tails; interval LDL',
            'dyadic_rounding_bits':BITS,'pi_enclosure':PI.record(),
            'pi_identity':'pi=16*atan(1/5)-4*atan(1/239)',
            'atan_terms':[64,24],'sine_cosine_taylor_degree':159,'exponential_taylor_degree':100,
            'lengths_exact':list(map(str,lengths)),'widths_exact':list(map(str,widths)),
            'bottoms_exact':list(map(str,bottoms)),'energy_over_pi_squared_exact':str(energy),
            'area_exact':str(area),'cutoffs':cutoffs,
            'tail_caps_over_pi_intervals':[x.record() for x in caps],
            'feature_order':[{k:f[k] for k in ('piece','mode','kind','sign')} for f in features],
            'full_gram_entry_intervals':[[x.record() for x in row] for row in gram],
            'full_inertia_matrix_intervals':[[x.record() for x in row] for row in matrix],
            'ldl_pivot_intervals':[x.record() for x in pivots],'ldl_pivot_signs':signs,
            'certified_inertia':{'positive':1,'negative':7,'zero':0},
            'signature_positive_index':1,'certified_signed_upper_index':0,
            'exact_separated_count':1,
            'continuum_conclusion_with_RESULT_analytic_inputs':'N_strict(9*pi^2)=1',
            'verification_limit':'Python certifies finite interval arithmetic. The continuum trace, tail, signed-index and variational arguments are in RESULT.md; none is Lean formalized.'}


def main():
    result=certify()
    output=Path(__file__).with_name('signed_certificate.json')
    output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({key:result[key] for key in ('status','certified_inertia','ldl_pivot_signs',
                     'certified_signed_upper_index','exact_separated_count','continuum_conclusion_with_RESULT_analytic_inputs')},indent=2))


if __name__=='__main__':
    main()
