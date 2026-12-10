#!/usr/bin/env python3
"""Arb certificate for finite angular phase quantiles, using a certified disk-root receipt."""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'): os.environ[name]='1'
import hashlib,json,math,bisect,argparse
from pathlib import Path
from fractions import Fraction
import numpy as np
from scipy.special import jv,yv
from flint import arb,ctx
ctx.prec=160
HERE=Path(__file__).resolve().parent
INPUT=HERE.parents[1]/'2026-10-14-eccentric-annuli-baseline'/'computations'/'certified_disk_screen_wide.json'

def arbf(q):
    q=Fraction(q);return arb(q.numerator)/q.denominator

def proposer(x,y):
    M=int(math.ceil(x))+10
    modes=np.arange(M+1)
    with np.errstate(divide='ignore',over='ignore',invalid='ignore'):
        aa=yv(modes,x)/jv(modes,x);bb=yv(modes,y)/jv(modes,y)
    mult=[1]+[2]*M
    aa=np.sort(np.repeat(aa,mult));bb=np.sort(np.repeat(bb,mult))
    pts=np.unique(np.concatenate([aa[np.isfinite(aa)],bb[np.isfinite(bb)]]))
    cs=(pts[:-1]+pts[1:])/2
    gains=np.searchsorted(aa,cs,side='right')-np.searchsorted(bb,cs,side='right')
    ix=np.argsort(gains)[::-1]
    # Prefer modest phase thresholds when equal gain is available.
    top=int(gains[ix[0]]);cand=cs[gains==top];c=float(cand[np.argmin(np.abs(cand))])
    return Fraction(c).limit_denominator(1000000),top

def qcount(E,c):
    x=arbf(E).sqrt();ca=arbf(c)
    # Integer bound M>=x, checked exactly below.
    M=math.ceil(math.sqrt(float(E)))+2
    assert Fraction(M*M)>E
    answer=0;positive=[];negative=[]
    for m in range(M+1):
        J=x.bessel_j(m);Y=x.bessel_y(m)
        assert J>0 or J<0,('J pole',E,m,str(J))
        z=Y/J-ca
        assert z>0 or z<0,('phase threshold undecided',E,m,str(z))
        if z>0:answer+=1 if m==0 else 2;positive.append(m)
        else:negative.append(m)
    # Beyond M, J_m(x)>0 and a_m(x) strictly decreases in integer m.
    assert z<0,('tail not yet below c',E,M,c)
    return answer,{'E':str(E),'c':str(c),'M':M,'positive_orders':positive,'negative_orders':negative,'tail_phase_minus_c':str(z)}

def main():
    p=argparse.ArgumentParser();p.add_argument('--max-radius',type=float,default=.8);a=p.parse_args()
    base=json.loads(INPUT.read_text());result=[];evaluations=0
    for block in base['counts']:
        r=Fraction(block['r_exact'])
        if float(r)>a.max_radius:continue
        cases=[]
        for v in block['unscreened_ranks']:
            rank=v['k'];E=Fraction(4*rank)/(1-r*r);F=r*r*E
            c,g=proposer(math.sqrt(float(E)),math.sqrt(float(F)))
            qo,ro=qcount(E,c);qi,ri=qcount(F,c)
            gain=qi-qo
            assert gain>=v['needed_negative_index'],(r,rank,gain,v,c)
            cases.append({'rank':rank,'needed':v['needed_negative_index'],'gain':gain,'threshold':str(c),'outer':ro,'inner':ri})
            evaluations+=ro['M']+ri['M']+2
        result.append({'r_exact':str(r),'cap':base['cap'],'disk_screen_residual_count':len(cases),'certified_cases':cases})
        print(str(r),len(cases),'all passed',flush=True)
    out={'status':'Arb phase-quantile certificate, conditional on new analytic index lemma and baseline root-count receipt','precision_bits':160,'root_receipt_sha256':hashlib.sha256(INPUT.read_bytes()).hexdigest(),'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'bessel_pairs_evaluated':evaluations,'results':result}
    (HERE/'certified_phase_screen.json').write_text(json.dumps(out,indent=2)+'\n')
    print('Bessel pairs',evaluations,flush=True)
if __name__=='__main__':main()
