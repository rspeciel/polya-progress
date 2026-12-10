#!/usr/bin/env python3
"""Interval certificate of rank 2001 on an all-offset continuum radius band.

This script adapts the explicit interval Bessel construction in
2026-10-16-eccentric-retained-phases/computations/
compact_core_retained_phase_certificate.py. It certifies a NEW parameter band;
it is not a proof of all eccentric-annulus Polya.

Anchor: k=9143/100, r0=41/200, mu=r0*k. Every integer shift satisfies
 sum_m |c_m(k)-c_(m-l)(mu)|^2 > 715/2,
and F0(k)-F0(mu)<203839/100. Thus the supplied retained-phase theorem gives
 N_(r0,d)(k^2)<2001 for every 0<=d<1-r0.
For r0<=r<=103/500 and 0<=d<1-r, hole inclusion gives the same count bound.
The exact check (1-(103/500)^2)*k^2/4>2001 then gives
 lambda_2001(r,d)>4*2001/(1-r^2) on this entire band.

Tail change from the small-frequency certificate:
  J_n(t)>0 when t^2<n^2-1/4, n>=1. Indeed w=sqrt(t)J_n(t)
  starts positive with positive derivative, and w''>=0 while w>0 in that
  interval, so it cannot have a first zero there.
  |J_n(t)|<=(t/2)^n/n! holds for all real t>0, from the normalized Poisson
  integral (DLMF 10.9.4). Thus the old alternating-series condition
  t^2/(4(M+1))<1 is not required. The Y recurrence and ratio-tail proof
  are unchanged. The terminal conditions are all checked by intervals.

Initial Bessel power-series remainders are explicit. All numerical signs
and final comparisons use outward-rounded mpmath.iv. This is a numerical
certificate conditional on the retained-phase theorem, not a formal proof
of that analytic theorem or an independent audit of mpmath arithmetic.

Run: python3 residual_band_certificate.py
Requires mpmath; writes its JSON receipt beside this source.
"""
from __future__ import annotations
from fractions import Fraction
import json, math, platform, time
from pathlib import Path
import mpmath
from mpmath import iv

def require(condition, message):
    if not condition: raise ArithmeticError(message)

def strict_sign(x):
    if x>0:return 1
    if x<0:return -1
    raise ArithmeticError(f'Uncertified sign: {x}')

def initial_values(t,n,terms=320):
    require(n in (0,1),'Initial order must be zero or one.')
    a=t*t/4; b=(t/2)**n; harmonic=iv.mpf(n)
    js,hs=b,harmonic*b
    for ell in range(1,terms+1):
        b=-b*a/(ell*(n+ell))
        harmonic+=iv.mpf(1)/ell+iv.mpf(1)/(n+ell)
        js+=b; hs+=harmonic*b
    first=abs(b)*a/((terms+1)*(n+terms+1))
    rho=a/((terms+2)*(n+terms+2))
    require(0<rho and rho<1,'Power-series tail ratio failed.')
    jt=first/(1-rho)
    ht=first*((n+2*(terms+1))/(1-rho)+2*rho/(1-rho)**2)
    js+=iv.mpf([-1,1])*jt;hs+=iv.mpf([-1,1])*ht
    finite=iv.mpf(0) if n==0 else 2/t
    ys=(-finite+2*(iv.ln(t/2)+iv.euler)*js-hs)/iv.pi
    return js,ys

def data(t,M=150):
    j0,y0=initial_values(t,0);j1,y1=initial_values(t,1)
    js,ys=[j0,j1],[y0,y1]
    for n in range(1,M+1):
        js.append(2*n/t*js[-1]-js[-2])
        ys.append(2*n/t*ys[-1]-ys[-2])
    require(t*t<iv.mpf(M)**2-iv.mpf(1)/4,'ODE positivity onset failed.')
    require(ys[M]<0 and ys[M+1]<0,'Negative Y tail failed.')
    require(abs(ys[M+1])/abs(ys[M])>=M/t and M/t>1,
            'Y-growth induction cannot start.')
    signs=[strict_sign(j) for j in js[:M+1]]
    require(signs[-1]==1,'Terminal J sign failed.')
    radial=[0]*(M+1)
    for n in range(M-1,-1,-1):
        radial[n]=radial[n+1]+int(signs[n]!=signs[n+1])
    D=radial[0]+2*sum(radial[1:]);Ffinite=iv.mpf(D);a={}
    for n in range(-M,M+1):
        j,y=js[abs(n)],ys[abs(n)];q=y/j
        Ffinite+=iv.mpf(1)/2+iv.atan2(q,iv.mpf(1))/iv.pi
        denom=j*j+y*y
        a[n]=(-2*j*j/denom,-2*j*y/denom)
    n=M+1
    first_ratio=(t/2)**n/math.factorial(n)*t/(M*abs(ys[M]))
    rho=t*t/(2*n*(n+1))
    require(0<rho and rho<1,'Angular tail ratio failed.')
    ratio_sum=first_ratio/(1-rho)
    Ftail=2*ratio_sum/iv.pi;l1tail=4*ratio_sum
    require(l1tail<iv.mpf(1)/10**25,'Unexpectedly large angular tail.')
    return dict(D=D,Ffinite=Ffinite,Ftail=Ftail,a=a,l1tail=l1tail,M=M)

def replay(precision):
    iv.dps=precision;k=iv.mpf(9143)/100;mu=k*41/200
    outer,inner=data(k,150),data(mu,65)
    require([outer['D'],inner['D']]==[2043,78],'Disk counts failed.')
    Fupper=outer['Ffinite']+outer['Ftail']-inner['Ffinite']
    require(Fupper<iv.mpf(203839)/100,'F-difference bound failed.')
    a,b=outer['a'],inner['a'];shiftlimit=outer['M']+inner['M']
    selfnorm=sum(ar*ar+ai*ai for ar,ai in a.values())
    selfnorm+=sum(br*br+bi*bi for br,bi in b.values())
    tailloss=4*(outer['l1tail']+inner['l1tail'])
    target=iv.mpf(715)/2
    for shift in range(-shiftlimit,shiftlimit+1):
        cross=iv.mpf(0)
        for n,(ar,ai) in a.items():
            if n-shift in b:
                br,bi=b[n-shift];cross+=ar*br+ai*bi
        require(selfnorm-2*cross-tailloss>target,f'Shift {shift} failed.')
    require(selfnorm-tailloss>target,'Disjoint-support shifts failed.')
    countupper=iv.mpf(203839)/100-target/(3*iv.pi)
    require(countupper<iv.mpf(200049)/100,'Count bound failed.')
    k_exact=Fraction(9143,100);rmax=Fraction(103,500)
    Weyl_at_rmax=(1-rmax*rmax)*k_exact*k_exact/4
    require(Weyl_at_rmax>2001,'Frequency does not exceed target at band end.')
    return dict(status='Interval-certified numeric inputs; uses the supplied retained-phase theorem.',
                anchor_k='9143/100',anchor_r='41/200',anchor_mu=str(k_exact*Fraction(41,200)),
                disk_counts=[2043,78],F_difference_strict_upper_bound='203839/100',
                all_integer_shift_H_strict_lower_bound='715/2',
                all_offset_count_strict_upper_bound='200049/100',
                inclusive_integer_count_upper_bound=2000,
                certified_rank=2001,radius_band=['41/200','103/500'],
                displacement_range='Every 0 <= d < 1-r',
                Weyl_term_at_upper_radius=str(Weyl_at_rmax),
                conclusion='lambda_2001(r,d) > 8004/(1-r^2) on the entire band.',
                angular_cutoffs=[outer['M'],inner['M']],finite_shifts_checked=2*shiftlimit+1,
                other_shifts='Uniform disjoint-support test with the same l1-tail bound.',
                each_C_minus_I_l1_tail_strict_upper_bound='1/10^25',
                initial_series_terms=320)

def main():
    started=time.time();a=replay(180);b=replay(240)
    require(a==b,'Two interval-precision replays disagree.')
    a['replayed_decimal_precisions']=[180,240]
    a['environment']=dict(python=platform.python_version(),mpmath=mpmath.__version__)
    a['runtime_seconds']=time.time()-started
    Path(__file__).with_suffix('.json').write_text(json.dumps(a,indent=2))
    print(json.dumps(a,indent=2))

if __name__=='__main__':main()
