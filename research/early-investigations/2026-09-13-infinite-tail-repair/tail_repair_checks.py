"""Finite diagnostics and exact checks for the infinite tail-repair construction.
The infinite theorem is proved in the report, not by these truncations.
Run: python3 -B tail_repair_checks.py
Requires mpmath and sympy. Writes tail_repair_checks.json beside this file.
"""
from fractions import Fraction as F
from pathlib import Path
import json
import mpmath as mp
import sympy as sp


def mult(l): return 4*l-3

def cumulative(l): return 2*l*l-l

def poly(l): return 4*l*l-6*l+5


def base_flow(N):
    b={(1,2):F(30,19),(1,3):F(8,19),(2,3):F(220,19)}
    b.update({(l,l+1):F(2*cumulative(l)) for l in range(3,N+1)})
    return b


def finite_flow(N, epsilon):
    b=base_flow(N)
    shortcuts={}
    for h in range(6,N+1):
        for i in range(1,(h-4)//2+1):
            c=epsilon*F(1,2**i*h**5)
            shortcuts[i,h]=c
            b[i,h]=b.get((i,h),F(0))+c
            for l in range(i,h):
                b[l,l+1]-=c
    return b,shortcuts


def solve_finite(N,epsilon,dps=90):
    mp.mp.dps=dps
    b,shortcuts=finite_flow(N,epsilon)
    conv=lambda f:mp.mpf(f.numerator)/f.denominator
    A=mp.matrix(N,N); rhs=mp.matrix(N,1)
    for l in range(1,N+1):
        row={l:F(-6*mult(l))}
        for (i,h),v in b.items():
            if i==l: row[h]=row.get(h,F(0))+v
            if h==l: row[i]=row.get(i,F(0))-v
        rhs[l-1]=-conv(row.pop(1,F(0))*F(93,23))
        for j,v in row.items(): A[l-1,j-2]=conv(v)
    answer=mp.lu_solve(A,rhs)
    lam=[mp.mpf(0),mp.mpf(93)/23]+list(answer)
    # Beyond the final shortcut endpoint the original recurrence is exact.
    for l in range(N+1,4*N):
        lam.append((3*mult(l)*lam[l]+cumulative(l-1)*lam[l-1])/cumulative(l))
    LL=len(lam)-1
    # Alternating tail representation from the last two levels; the omitted
    # tail is bounded by the first alternating term.
    uL=lam[LL]/poly(LL)
    D=cumulative(LL-1)*poly(LL-1)*poly(LL)*(lam[LL]/poly(LL)-lam[LL-1]/poly(LL-1))
    alpha=uL
    d=-D
    for l in range(LL,LL+1000):
        alpha+=d/(cumulative(l)*poly(l)*poly(l+1)); d=-d
    alpha_err=abs(d)/(cumulative(LL+1000)*poly(LL+1000)*poly(LL+1001))
    # Source values and moment residuals on all altered rows.
    records=[]; residual=mp.mpf(0)
    for l in range(1,N+1):
        first=mp.mpf(0); second=mp.mpf(0); source=mp.mpf(0)
        for (i,h),v in b.items():
            vv=conv(v)
            if i==l:
                first+=vv; second+=vv*(lam[h]-lam[i]); source+=vv*(1/lam[i]+1/lam[h])
            if h==l:
                first-=vv; second+=vv*(lam[h]-lam[i]); source-=vv*(1/lam[i]+1/lam[h])
        residual=max(residual,abs(first-2*mult(l)),abs(second-4*mult(l)*lam[l]))
        records.append({'level':l,'multiplicity':mult(l),'lambda':mp.nstr(lam[l],60),
                        'trace_source':mp.nstr(source,60),'weighted_source_l5':mp.nstr(l**5*source,40)})
    E=lam[2]; a1=lam[1]; Q=2*E/(3*alpha)
    y=mp.findroot(lambda y:2*mp.log(1+y)-y,2.5); beta=y/2
    weight=(E/a1+5)/(Q*beta)
    amp2=conv(b[1,2])*(E-a1)/(20*E)
    schur=min(a1/E-5*amp2,1-5*amp2)
    # Truncated third coordinate moment at level 1, counting all states at h.
    moment=sum(lam[h]*(lam[h]-lam[1])*conv(v) for (i,h),v in shortcuts.items() if i==1)
    s=lambda x:mp.nstr(x,60)
    return {'N':N,'epsilon':str(epsilon),'dps':dps,'alpha':s(alpha),'alpha_tail_error_bound':s(alpha_err),
            'polya_ratio_two_copy':s(E/(9*alpha)),'profile_weight_sum':s(weight),'schur_min':s(schur),
            'max_altered_row_residual':s(residual),'minimum_weighted_source':s(min(mp.mpf(r['weighted_source_l5']) for r in records)),
            'level1_shortcut_third_moment':s(moment),'third_moment_divided_by_epsilon':s(moment/conv(epsilon)),
            'levels':records,
            'flows':[{'i':i,'h':h,'b':str(v)} for (i,h),v in sorted(b.items())]}


def exact_checks():
    # Exact rerouting and first/second-moment identity in a finite truncation.
    N=10; eps=F(1,1000); b,c=finite_flow(N,eps)
    A=sp.zeros(N,N); rhs=sp.zeros(N,1)
    cv=lambda z:sp.Rational(z.numerator,z.denominator)
    for l in range(1,N+1):
        row={l:F(-6*mult(l))}
        for (i,h),v in b.items():
            if i==l: row[h]=row.get(h,F(0))+v
            if h==l: row[i]=row.get(i,F(0))-v
        rhs[l-1]=-cv(row.pop(1,F(0))*F(93,23))
        for j,v in row.items(): A[l-1,j-2]=cv(v)
    sol=A.inv()*rhs
    lam=[sp.Integer(0),sp.Rational(93,23)]+list(sol)
    checks=[]
    for l in range(1,N+1):
        div=sum(v for (i,h),v in b.items() if i==l)-sum(v for (i,h),v in b.items() if h==l)
        variance=sum(cv(v)*(lam[h]-lam[i]) for (i,h),v in b.items() if i==l or h==l)
        checks.append(div==2*mult(l) and variance==4*mult(l)*lam[l])
    assert all(checks)
    assert all(v>0 for v in b.values())
    assert all(lam[l+1]>lam[l] for l in range(1,N+1))
    u=F(5,9)
    log_margin=2*sum(u**(2*k+1)/F(2*k+1) for k in range(4))-F(5,4)
    assert log_margin==F(168565,133923132)>0
    # The inverse formulas used in the report.
    r1,r2=sp.symbols('r1 r2')
    head=sp.Matrix([[sp.Rational(30,19),sp.Rational(8,19)],[-30,sp.Rational(220,19)]])
    hs=head.inv()*sp.Matrix([r1,r2])
    # Polynomial recurrence and flux identity.
    l=sp.symbols('l',integer=True,positive=True)
    ff=lambda x:4*x*x-6*x+5; MM=lambda x:2*x*x-x
    assert sp.expand(MM(l)*ff(l+1)-3*(4*l-3)*ff(l)-MM(l-1)*ff(l-1))==0
    assert sp.simplify(2*MM(l)*(1/ff(l)+1/ff(l+1))-(2-30/(ff(l)*ff(l+1))))==0
    return {'N':N,'epsilon':str(eps),'all_row_moments_exact':all(checks),'all_flows_positive':True,
            'levels_strictly_increasing':True,'polynomial_and_flux_identities_exact':True,
            'head_inverse':[str(z) for z in hs],
            'log_7_over_2_lower_bound_margin_above_5_over_4':str(log_margin),
            'lambda_exact':[str(v) for v in lam[1:]],
            'flows_exact':[{'i':i,'h':h,'b':str(v)} for (i,h),v in sorted(b.items())]}

if __name__=='__main__':
    exact=exact_checks()
    runs=[]
    for N,eps in [(16,F(1,100)),(32,F(1,100)),(64,F(1,100)),(32,F(1,10**40))]:
        result=solve_finite(N,eps)
        runs.append(result)
        print({k:result[k] for k in ['N','epsilon','alpha','polya_ratio_two_copy','profile_weight_sum','minimum_weighted_source','third_moment_divided_by_epsilon']},flush=True)
    output={'scope':'Exact finite checks and high-precision finite-cutoff diagnostics; no numerical proof of the infinite theorem.',
            'exact':exact,'runs':runs}
    Path(__file__).with_suffix('.json').write_text(json.dumps(output,indent=2))
