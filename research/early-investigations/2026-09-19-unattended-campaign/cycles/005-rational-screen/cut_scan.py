#!/usr/bin/env python3
"""Exact finite rational neck-height comparisons, not a domain spectrum."""
import argparse,json
from fractions import Fraction as F
from pathlib import Path

def modes(width,height,energy):
    strict=[];equal=[];p=1
    while F(p*p)/width**2<=energy:
        q=0
        while (F(q)+F(1,2))**2/height**2<=energy:
            val=F(p*p)/width**2+(F(q)+F(1,2))**2/height**2
            if val<energy: strict.append([p,q,str(val)])
            if val==energy: equal.append([p,q,str(val)])
            q+=1
        p+=1
    return {'strict':strict,'equal':equal,'strict_count':len(strict),'inclusive_count':len(strict)+len(equal)}

def atan(x,n):
    return sum(((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(n+1)),F(0))

def run(L,w,d,a,b,e):
    assert L>0 and 0<2*a<w<1 and d>0 and b>0 and e>0
    area=L*(1+w*d+2*a*b)
    lo=16*atan(F(1,5),21)-4*atan(F(1,239),20)
    hi=16*atan(F(1,5),20)-4*atan(F(1,239),21)
    budget_lo=area*e*lo/4;budget_hi=area*e*hi/4
    floor=budget_lo.numerator//budget_lo.denominator
    assert floor==budget_hi.numerator//budget_hi.denominator
    rows=[]
    for j in range(65):
        t=j*b/64
        strip=modes(F(L),1+t,e);ch=modes(w,d+b-t,e)
        rows.append({'j':j,'t':str(t),'strip':strip,'chamber':ch,'inclusive_upper_count':strip['inclusive_count']+L*ch['inclusive_count'],'strict_upper_count':strip['strict_count']+L*ch['strict_count']})
    best=min(rows,key=lambda r:r['inclusive_upper_count'])
    return {'status':'Exact finite upper-count comparisons; no continuum eigenvalue solve or optimality over all cuts','parameters':dict(L=L,w=str(w),d=str(d),a=str(a),b=str(b),e=str(e),area=str(area)),'budget_interval':[str(budget_lo),str(budget_hi)],'target_rank':floor+1,'cut_count':65,'minimum_inclusive_upper_count':best['inclusive_upper_count'],'first_minimizing_j':best['j'],'excluded':best['inclusive_upper_count']<=floor,'rows':rows}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--L',type=int,required=True)
    for x in ['w','d','a','b','e']:p.add_argument('--'+x,type=F,required=True)
    p.add_argument('--output',required=True,type=Path);v=p.parse_args()
    result=run(v.L,v.w,v.d,v.a,v.b,v.e)
    v.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({x:result[x] for x in ['parameters','target_rank','minimum_inclusive_upper_count','first_minimizing_j','excluded']}))
