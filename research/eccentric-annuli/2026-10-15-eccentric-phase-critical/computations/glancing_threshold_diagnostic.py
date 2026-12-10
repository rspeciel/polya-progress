#!/usr/bin/env python3
"""Finite-frequency diagnostics of the proved transported-threshold expression.
No interval Bessel/tail certification; no assertion of an optimal profile.
"""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[name]='1'
import json, math, time, argparse
from pathlib import Path
import numpy as np
from scipy.special import jv,yv
HERE=Path(__file__).resolve().parent

def phases(t,M):
    m=np.arange(M+1);J=jv(m,t);Y=yv(m,t)
    raw=np.arctan2(Y,J);rev=raw[::-1]
    # Integer winding avoids long floating accumulation of multiples of 2pi.
    turns=np.r_[0,np.cumsum(np.rint(np.diff(rev)/(2*np.pi)).astype(np.int64))][::-1]
    assert J[-1]>=0 and Y[-1]<0 and abs(raw[-1]+np.pi/2)<.001
    increments=np.diff(raw)/np.pi-2*np.diff(turns)
    assert np.max(np.abs(increments))<.6
    return raw,turns

def cubic(u):
    z=np.clip(u,0,1);return z*z*(3-2*z)

def test(k,s,verify=False):
    delta=s*math.sqrt(k);rank=round((2*k*delta-delta*delta)/4)
    k=2*rank/delta+delta/2;mu=k-delta
    M=math.ceil(k+20*k**(1/3)+50)
    outer,to=phases(k,M);inner,ti=phases(mu,M)
    # Sum angular multiplicities without subtracting two O(k^2) phase traces.
    fractional=(outer-inner)/np.pi
    winding=2*(ti-to)
    Bdiff=float(2*np.sum(winding,dtype=np.int64)-winding[0])+2*np.sum(fractional)-fractional[0]
    baseline=Bdiff-rank
    sc_o=np.sin(outer)*np.cos(outer); cc_o=np.cos(outer)**2
    sc_i=np.sin(inner)*np.cos(inner); cc_i=np.cos(inner)**2
    lengths=sorted(set(float(min(.95*mu,max(1,L))) for L in
        list(k*np.array([.0001,.0003,.001,.003,.01,.03,.1,.2,.4,.6,.8]))+
        list(delta*np.array([1,3,10,30,100]))))
    rows=[];best=None
    for L in lengths:
        first=max(1,math.floor(mu-L)-2);idx=np.arange(first,M+1)
        shape=cubic((idx-(mu-L))/L)
        # The sequence is zero before first and constant after M; include edges.
        ds=np.diff(np.r_[0.,shape,1.]);d2=np.diff(np.r_[0.,ds,0.])
        norm1_base=2*np.sum(np.abs(d2));norm2_base=2*np.dot(ds,ds)
        for H in (1.,1.5,2.,3.,4.,6.,10.):
            h=H*shape
            co=np.arctan2(-h*cc_o[first:],1-h*sc_o[first:])
            ci=np.arctan2(-h*cc_i[first:],1-h*sc_i[first:])
            untransported=baseline+2*np.sum(co-ci)/np.pi
            norm1=H*norm1_base;norm2=H*H*norm2_base
            transport=delta*delta*(norm1+norm2)/(4*np.pi)
            value=untransported+transport
            row=dict(H=H,L=L,untransported_excess=float(untransported),
                     transport_cost=float(transport),upper_bound_excess=float(value),
                     second_difference_l1=float(norm1),first_difference_l2_squared=float(norm2))
            row['tight_f_second_excess']=float(untransported+delta*delta*(norm1+9/(8*math.sqrt(3))*norm2)/(4*np.pi))
            rows.append(row)
            if best is None or value<best['upper_bound_excess']:best=row
    answer=dict(k=k,mu=mu,delta=delta,s=delta/math.sqrt(k),rank=rank,M=M,
                radial_admissible=mu/k<rank/(rank+1),uniform_average_excess=float(baseline),
                best=best,best_tight=min(rows,key=lambda v:v['tight_f_second_excess']),
                profiles_tested=len(rows),rows=rows)
    if verify:
        h=best['H']*cubic((np.arange(M+1)-(mu-best['L']))/best['L'])
        disk_modes=(np.floor(outer/np.pi+.5)-np.floor(inner/np.pi+.5)).astype(np.int64)+winding
        disk_difference=int(2*np.sum(disk_modes,dtype=np.int64)-disk_modes[0])
        fd=(np.arctan(np.tan(outer)-h)-np.arctan(np.tan(inner)-h))/np.pi
        direct=disk_difference-rank+2*np.sum(fd)-fd[0]
        answer['verification']=dict(direct_disk_plus_f_excess=float(direct),
            continuous_phase_excess=best['untransported_excess'],
            discrepancy=float(direct-best['untransported_excess']))
    return answer

def main(large):
    tic=time.time();rows=[]
    cases=[(k,s) for k in (1000.,10000.,100000.) for s in (.01,.1,.3,1/math.sqrt(2),1.,2.,4.)]
    if large:cases += [(1000000.,s) for s in (.01,.1,1/math.sqrt(2),1.,4.)]
    for k,s in cases:
        row=test(k,s);rows.append(row)
        b=row['best']; print('k',round(row['k'],3),'s',round(row['s'],4),
            'best',round(b['upper_bound_excess'],6),'H',b['H'],'L/k',round(b['L']/row['k'],5),
            'raw',round(b['untransported_excess'],6),'cost',round(b['transport_cost'],6),flush=True)
        receipt=dict(status='floating-point diagnostic of a proved upper-bound expression; Bessel branches/tails and arithmetic are not certified',
            profile='H chi((|m|-(mu-L))/L), cubic chi; worst admissible displacement replaced by x=delta',
            elapsed_seconds=time.time()-tic,cases_completed=len(rows),rows=rows)
        (HERE/'glancing_threshold_diagnostic.json').write_text(json.dumps(receipt,indent=2)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--large',action='store_true')
    p.add_argument('--crosscheck',action='store_true');a=p.parse_args()
    if a.crosscheck:
        rows=[]
        for k,s in [(1000,1),(10000,4),(1000000,1/math.sqrt(2))]:
            row=test(k,s,verify=True)
            rows.append({name:row[name] for name in ('k','mu','rank','verification')})
        (HERE/'glancing_formula_crosscheck.json').write_text(json.dumps(dict(
            status='floating-point cross-check of two distinct exact formulas, not a special-function certificate',
            rows=rows),indent=2)+'\n')
    else:main(a.large)
