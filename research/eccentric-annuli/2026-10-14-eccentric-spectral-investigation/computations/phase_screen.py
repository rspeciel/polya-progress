#!/usr/bin/env python3
"""Diagnostic only: displacement-independent boundary index via phase interlacing."""
import json, math
from pathlib import Path
import numpy as np
from scipy.special import jv, yv, jn_zeros
from scipy.optimize import minimize_scalar

ROOT = Path(__file__).resolve().parent

def phases(x, mmax):
    m = np.arange(mmax+1)
    with np.errstate(divide='ignore', over='ignore', invalid='ignore'):
        p = yv(m,x)/jv(m,x)
    p = np.nan_to_num(p, nan=-np.inf, neginf=-np.inf, posinf=np.inf)
    return np.repeat(p, [1]+[2]*mmax)

def index_gain(k, r):
    mmax = int(np.ceil(k))+24
    outer, inner = phases(k,mmax), phases(r*k,mmax)
    choices=np.unique(np.concatenate([outer[np.isfinite(outer)],inner[np.isfinite(inner)]]))
    choices=(choices[:-1]+choices[1:])/2
    # Q_r(c)-Q_1(c), with both strict > counts. Midpoints avoid crossings.
    oi=np.sort(outer); ii=np.sort(inner)
    gains=np.searchsorted(oi,choices,side='right')-np.searchsorted(ii,choices,side='right')
    best=int(np.argmax(gains))
    return int(max(0,gains[best])), float(choices[best]), float(np.max(outer))

def run(radii=(.45,.5,.6,.7,.8,.9,.95,.99),cap=2000):
    kmax=math.sqrt(4*cap/(1-max(radii)**2))
    # Bessel root counts; the diagnostics below never certify root location.
    roots=[]
    for m in range(math.ceil(kmax)+1):
        rr=jn_zeros(m,math.ceil(kmax/math.pi)+2)
        roots.extend(np.repeat(rr[rr<=kmax],1 if m==0 else 2))
    roots=np.sort(roots)
    result=[]
    for r in radii:
        row={'radius':r,'cap':cap,'residuals':[],'phase_residuals':[],'closed':[]}
        for rank in range(1,cap+1):
            k=math.sqrt(4*rank/(1-r*r))
            count=int(np.searchsorted(roots,k,side='right')-np.searchsorted(roots,r*k,side='right'))
            needed=count-rank+1
            if needed<=0: continue
            gain,c,m=index_gain(k,r)
            v={'rank':rank,'k':k,'disk_difference':count,'needed':needed,'gain':gain,'threshold':c,'max_outer_phase':m}
            row['residuals'].append(v)
            row['closed' if gain>=needed else 'phase_residuals'].append(rank)
        result.append(row)
        print(r, 'disk residuals',len(row['residuals']),'closed',len(row['closed']),'remaining',len(row['phase_residuals']), 'first remaining',row['phase_residuals'][:30],flush=True)
    return result

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--cap',type=int,default=2000);p.add_argument('--radii',type=float,nargs='*',default=[.45,.5,.6,.7,.8,.9,.95,.99]);a=p.parse_args()
    data=run(tuple(a.radii),a.cap)
    (ROOT/('phase_screen_cap%d.json'%a.cap)).write_text(json.dumps({'status':'ordinary floating-point diagnostic, no certified Bessel bounds','results':data},indent=2)+'\n')
