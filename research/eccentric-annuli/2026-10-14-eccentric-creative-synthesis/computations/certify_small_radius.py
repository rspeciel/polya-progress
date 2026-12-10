#!/usr/bin/env python3
"""All-rank r<=41/200 closure, using freshly replayed disk-root enclosures.

Imports the existing root catalog as proposed brackets only. Rechecks its
complete Sturm mesh through frequency 512, every relevant bracket sign,
the previous rational radius cover through rank 2000, and the new analytic
deficit envelope between frequencies 80 and 512 and on the infinite tail.
Run with python-flint installed; output is written only beside this script.
"""
from bisect import bisect_right
from fractions import Fraction
from pathlib import Path
import hashlib, json, math, time
from flint import arb, ctx

HERE=Path(__file__).resolve().parent
BASE=HERE.parents[1]/'2026-10-14-eccentric-annuli-baseline'/'computations'
ctx.prec=128
R=Fraction(41,200)
T=512
calls=0
maxprec=128

def ball(x):
    x=Fraction(x)
    return arb(x.numerator)/x.denominator

def sign(m,x):
    global calls,maxprec
    calls+=1
    for prec in (128,256,512,1024,2048):
        ctx.prec=prec
        y=ball(x).bessel_j(m)
        if y>0 or y<0:
            s=1 if y>0 else -1
            maxprec=max(maxprec,prec)
            ctx.prec=128
            return s
    raise ArithmeticError(('undecidable sign',m,str(x)))

def digest(path): return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    start=time.time()
    source=BASE/'certified_disk_screen_wide.json'
    data=json.loads(source.read_text())
    roots=[q for q in data['root_brackets'] if Fraction(q['hi'])<T]
    assert not any(Fraction(q['lo'])<=T<=Fraction(q['hi']) for q in data['root_brackets'])
    bymode={m:[] for m in range(T)}
    for q in roots:
        assert q['multiplicity']==(1 if q['m']==0 else 2)
        bymode[q['m']].append(q)
    for m in range(T):
        rs=sorted(bymode[m],key=lambda q:q['n'])
        assert [q['n'] for q in rs]==list(range(1,len(rs)+1))
        a=Fraction(2) if m==0 else (Fraction(1,2) if m==1 else Fraction(m-1))
        sa=sign(m,a);seen=0
        while a<T:
            b=min(a+2,Fraction(T));sb=sign(m,b)
            if sa!=sb:
                q=rs[seen];lo=Fraction(q['lo']);hi=Fraction(q['hi'])
                assert a<=lo<hi<=b
                assert sign(m,lo)==sa and sign(m,hi)==sb
                seen+=1
            a,sa=b,sb
        assert seen==len(rs)
        if m%64==0: print(json.dumps({'replayed_order':m,'sign_calls':calls}),flush=True)

    # Independent exact replay of every original radius-box/rank assertion.
    coverpath=BASE/'certified_radius_cover.json'
    cover=json.loads(coverpath.read_text())
    cells=sorted(cover['accepted_boxes'],key=lambda z:Fraction(z['a']))
    assert not cover['unresolved_boxes'] and cover['cap']==2000
    assert Fraction(cells[0]['a'])==0 and Fraction(cells[-1]['b'])==Fraction(2,5)
    assert all(Fraction(a['b'])==Fraction(b['a']) for a,b in zip(cells,cells[1:]))
    lows=sorted([Fraction(q['lo'])**2 for q in roots for _ in range(q['multiplicity'])])
    highs=sorted([Fraction(q['hi'])**2 for q in roots for _ in range(q['multiplicity'])])
    tested=0
    for cell in cells:
        a,b=Fraction(cell['a']),Fraction(cell['b'])
        for k in range(1,2001):
            outer=4*k/(1-b*b);inner=4*k*a*a/(1-a*a)
            assert outer<T*T
            o=bisect_right(lows,outer);i=bisect_right(highs,inner)
            assert o-i<k
            assert o==cell['outer_upper_counts'][k-1]
            assert i==cell['inner_lower_counts'][k-1]
            tested+=1

    pi=arb.pi();kap=(arb(9)/8).root(3)
    a=arb(1)/2-1/pi
    b=arb(3)/10*kap*((pi/4)**2).root(3)
    c=arb(8)/15+1/pi
    B=((23*pi/30)**2).root(3)*(kap-arb(23)/25)
    beta=arb(7)/30
    def U(t): return c*t+B*t.root(3)+beta
    assert B>0
    assert U(ball(R)*80)>4
    # g(t)=t²/4-count-U(Rt) is increasing between disk eigenfrequencies.
    derivative=arb(40)-c*ball(R)-(B*ball(R).root(3)/3)/(arb(80)**2).root(3)
    assert derivative>0
    tail=(a-c*ball(R))*T-(b+B*ball(R).root(3))*arb(T).root(3)-arb(29)/60
    assert tail>0

    ordered=sorted(roots,key=lambda q:Fraction(q['lo']))
    assert all(Fraction(x['hi'])<Fraction(y['lo']) for x,y in zip(ordered,ordered[1:]))
    count=bisect_right(lows,Fraction(80**2))
    assert count==bisect_right(highs,Fraction(80**2))
    margins=[]
    margin=arb(1600)-count-U(ball(R)*80)
    assert margin>0
    margins.append({'frequency':'80','count':count,'margin':str(margin)})
    count=0
    for q in ordered:
        count+=q['multiplicity']
        lo=Fraction(q['lo']);hi=Fraction(q['hi'])
        if hi<=80: continue
        assert lo>80
        x=ball(lo)
        margin=x*x/4-count-U(ball(R)*x)
        assert margin>0,(q,str(margin))
        margins.append({'m':q['m'],'n':q['n'],'lo':str(lo),'hi':str(hi),
                        'count':count,'margin':str(margin)})

    result={'status':'passed','radius_ratio':'41/200','all_offsets':True,'all_ranks':True,
      'analytic_inputs':'disk deficit estimates derived from FLPS Theorem 1.4 / Corollary 1.7 in circular_polya.tex',
      'frequency_interval_certified':['80','512'],'tail_starts':'512',
      'tail_margin':str(tail),'between_roots_derivative_lower':str(derivative),
      'root_brackets_replayed':len(roots),'sign_evaluations':calls,'maximum_precision_bits':maxprec,
      'radius_cells_replayed':len(cells),'radius_rank_inequalities_replayed':tested,
      'minimum_middle_margin':min(float(arb(q['margin']).mid()) for q in margins),
      'constants':{name:str(value) for name,value in [('a',a),('b',b),('c',c),('B',B)]},
      'middle_enclosures':margins,'catalog_sha256':digest(source),'cover_sha256':digest(coverpath),
      'script_sha256':digest(Path(__file__)),'elapsed_seconds':time.time()-start}
    (HERE/'small_radius_certificate.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='middle_enclosures'}),flush=True)

if __name__=='__main__': main()
