#!/usr/bin/env python3
"""Arb disk-root counts, then exact rational Pólya-threshold screens.

Completeness: u(x)=sqrt(x)J_m(x) satisfies
u''+[1-(m*m-1/4)/x**2]u=0. For m>=1 the coefficient is <=1,
so distinct positive zeros have spacing >=pi (Sturm comparison).
There are no zeros up to sqrt(m*m-1/4), by positivity and convexity.
Start at m-1 for m>=2, and 1/2 for m=1. For m=0, J_0>0 on [0,2]
by its alternating series, and the transformed coefficient on [2,infty)
is <=17/16; zero spacing >=4*pi/sqrt(17)>3. A mesh of width <=2
therefore has at most one zero per cell for every mode. All endpoint
signs are certified by Arb; sign-changing cells contain exactly one
simple zero. Each zero is enclosed by separately certified signs in
a narrow dyadic bracket. Modes m>=T cannot contribute below T, since
the disk Rayleigh quotient on angular mode m is >m*m.
"""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[key]='1'
import argparse
import bisect
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import time
import numpy as np
from scipy.optimize import brentq
from scipy.special import jv
from flint import arb, ctx

HERE=Path(__file__).resolve().parent
ctx.prec=128
MAX_PRECISION_USED=128

def sign(m,x):
    global MAX_PRECISION_USED
    for precision in [128,256,512,1024,2048,4096]:
        ctx.prec=precision
        value=arb(x).bessel_j(m)
        if value>0:
            MAX_PRECISION_USED=max(MAX_PRECISION_USED,precision);ctx.prec=128
            return 1
        if value<0:
            MAX_PRECISION_USED=max(MAX_PRECISION_USED,precision);ctx.prec=128
            return -1
    ctx.prec=128
    raise ArithmeticError(('uncertain Bessel sign',m,str(x),str(value)))

def root_catalog(T):
    roots=[]
    evaluations=0
    for m in range(math.ceil(T)):
        start=2. if m==0 else (.5 if m==1 else float(m-1))
        if start>=T: continue
        grid=np.arange(start,T,2.).tolist()+[float(T)]
        signs=[sign(m,x) for x in grid]
        evaluations+=len(grid)
        n=0
        for a,b,sa,sb in zip(grid[:-1],grid[1:],signs[:-1],signs[1:]):
            assert 0<b-a<=2
            if sa==sb: continue
            n+=1
            z=brentq(lambda x:jv(m,x),a,b,xtol=1e-13,rtol=1e-14)
            delta=2.**-30
            lo=max(a,z-delta);hi=min(b,z+delta)
            sl=sign(m,lo);sh=sign(m,hi)
            evaluations+=2
            assert sl==sa and sh==sb and sl!=sh
            roots.append({'m':m,'n':n,'lo':lo,'hi':hi,'multiplicity':1 if m==0 else 2})
        if m%20==0: print(json.dumps({'m':m,'T':T,'roots':len(roots)}),flush=True)
    return roots,evaluations

def count_bounds(roots,radii,cap):
    lo=[];hi=[]
    for root in roots:
        lo.extend([Fraction(root['lo'])**2]*root['multiplicity'])
        hi.extend([Fraction(root['hi'])**2]*root['multiplicity'])
    lo.sort();hi.sort()
    result=[]
    for label in radii:
        r=Fraction(label)
        assert 0<=r<1
        remaining=[];minimum_strict_margin=cap
        for k in range(1,cap+1):
            E=4*k/(1-r*r)
            outerlo=bisect.bisect_right(hi,E);outerhi=bisect.bisect_right(lo,E)
            innerlo=bisect.bisect_right(hi,r*r*E);innerhi=bisect.bisect_right(lo,r*r*E)
            assert outerlo==outerhi,(label,k,'outer undecidable')
            assert innerlo==innerhi,(label,k,'inner undecidable')
            bound=outerhi-innerlo
            minimum_strict_margin=min(minimum_strict_margin,k-bound)
            if bound>=k:
                remaining.append({'k':k,'disk_upper_count':bound,'needed_negative_index':bound-k+1})
        result.append({'r_exact':label,'cap':cap,'screened_ranks':cap-len(remaining),
                       'unscreened_ranks':remaining,'minimum_rank_minus_upper_count':minimum_strict_margin})
        print(json.dumps({'r':label,'unscreened_count':len(remaining)}),flush=True)
    return result

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--group',choices=['core','wide'],default='core')
    args=parser.parse_args()
    if args.group=='core':
        radii=['0.05','0.1','0.145','0.175','0.2','0.25','0.3','0.35','0.4']
    else:
        radii=['0.45','0.5','0.55','0.6','0.65','0.7','0.75','0.8','0.85','0.9','0.925','0.95','0.975','0.99']
    start=time.time();cap=2000;rmax=Fraction(radii[-1]);T=math.ceil(math.sqrt(float(4*cap/(1-rmax*rmax))))+2
    roots,evaluations=root_catalog(T)
    # The final +2 above puts every test threshold strictly below the end
    # of the root mesh. Certify this using exact rational arithmetic.
    assert Fraction(T*T)>4*cap/(1-rmax*rmax)
    counts=count_bounds(roots,radii,cap)
    payload={'status':'rigorous finite-radius disk-count screen conditional on Arb arithmetic and stated Sturm argument',
             'group':args.group,'precision_bits':128,'maximum_precision_bits':MAX_PRECISION_USED,'python_flint_version':'0.6.0',
             'cap':cap,'frequency_cutoff':T,'sign_evaluations':evaluations,
             'root_brackets':roots,'counts':counts,'elapsed_seconds':time.time()-start,
             'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    (HERE/f'certified_disk_screen_{args.group}.json').write_text(json.dumps(payload,indent=2)+'\n')
    print(json.dumps({k:v for k,v in payload.items() if k not in ('root_brackets','counts')}),flush=True)

if __name__=='__main__':main()
