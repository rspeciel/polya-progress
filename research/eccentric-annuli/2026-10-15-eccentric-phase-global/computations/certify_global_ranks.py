#!/usr/bin/env python3
"""Fresh finite-rank continuum cover, with uniform radial exclusion near r=1.

Arb validates every imported J root below cutoff, and every accepted phase
comparison. Exact rational disk bounds and radius joins complete the cover.
The analytic interface, tail, Sturm-completeness and radial lemmas are inputs.
"""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):os.environ[key]='1'
import json, math, hashlib, time, bisect
from pathlib import Path
from fractions import Fraction as Q
import numpy as np
from scipy.special import jv,yv
from flint import arb,ctx
ctx.prec=192
HERE=Path(__file__).resolve().parent
SRC=HERE.parents[1]/'2026-10-14-eccentric-annuli-baseline/computations/certified_disk_screen_wide.json'

def A(q):
    q=Q(q);return arb(q.numerator)/q.denominator

def root_replay(base,T):
    signs=0;chosen=[]
    def sg(m,x):
        nonlocal signs
        v=A(x).bessel_j(m);signs+=1
        assert v>0 or v<0,(m,x,str(v))
        return 1 if v>0 else -1
    for m in range(T):
        roots=[z for z in base['root_brackets'] if z['m']==m and Q(z['hi'])<T]
        assert all(not(Q(z['lo'])<=T<=Q(z['hi'])) for z in base['root_brackets'] if z['m']==m)
        start=Q(2) if m==0 else (Q(1,2) if m==1 else Q(m-1))
        xs=[start]
        while xs[-1]<T:xs.append(min(Q(T),xs[-1]+2))
        ss=[sg(m,x) for x in xs];assert ss[0]==1
        crosses=[(a,b,u,v) for a,b,u,v in zip(xs[:-1],xs[1:],ss[:-1],ss[1:]) if u!=v]
        assert len(crosses)==len(roots),(m,len(crosses),len(roots))
        for n,((a,b,u,v),z) in enumerate(zip(crosses,roots),1):
            lo,hi=Q(z['lo']),Q(z['hi'])
            assert a<=lo<hi<=b
            assert z['n']==n and z['multiplicity']==(1 if m==0 else 2)
            assert sg(m,lo)==u and sg(m,hi)==v
            chosen.append(z)
    return chosen,{'cutoff':T,'signs':signs,'brackets':len(chosen)}

def propose(E,F):
    x,y=math.sqrt(float(E)),math.sqrt(float(F));M=math.ceil(x)+24
    modes=np.arange(M+1);w=[1]+[2]*M
    with np.errstate(divide='ignore',over='ignore',invalid='ignore'):
        out=np.sort(np.repeat(yv(modes,x)/jv(modes,x),w))
        inn=np.sort(np.repeat(yv(modes,y)/jv(modes,y),w))
    pts=np.unique(np.r_[out[np.isfinite(out)],inn[np.isfinite(inn)]])
    cs=pts[:-1]/2+pts[1:]/2
    gains=np.searchsorted(out,cs,side='right')-np.searchsorted(inn,cs,side='right')
    best=int(gains.max());cand=cs[gains==best]
    c=float(cand[np.argmin(np.abs(cand))])
    return Q(c).limit_denominator(1000000),best

def phase_count(E,c):
    x=A(E).sqrt();cc=A(c);M=math.ceil(math.sqrt(float(E)))+2
    assert Q(M*M)>E
    pos=[];neg=[]
    m=0
    while m<=M:
        J=x.bessel_j(m);Y=x.bessel_y(m)
        assert J>0 or J<0,('J zero undecided',str(E),m,str(J))
        z=Y/J-cc
        assert z>0 or z<0,('phase sign undecided',str(E),str(c),m,str(z))
        (pos if z>0 else neg).append(m)
        if m==M and z>0:M+=1
        m+=1
    assert z<0,('tail exclusion failed',str(E),str(c),M)
    count=sum(1 if m==0 else 2 for m in pos)
    return count,{'energy':str(E),'threshold':str(c),'M':M,'positive_orders':pos,'negative_orders':neg,'tail_difference':str(z)}

def run(cap=64):
    begun=time.time();right=Q(cap,cap+1);T=math.ceil(math.sqrt(float(Q(4*cap)/(1-right*right))))+2
    base=json.loads(SRC.read_text());roots,replay=root_replay(base,T)
    lower=sorted(Q(z['lo'])**2 for z in roots for _ in range(z['multiplicity']))
    upper=sorted(Q(z['hi'])**2 for z in roots for _ in range(z['multiplicity']))
    assert Q(T*T)>Q(4*cap)/(1-right*right)
    print('fresh root replay',replay,flush=True)
    pending=[(Q(0),right)];cells=[];rejected=0;phase_cases=0;bessel_pairs=0;rank_tests=0;radial_tests=0
    def save():
        out={'status':'certified finite-rank continuum cover conditional on analytic lemmas stated in RESULT.md','cap':cap,'first_rank':4,'radius_left':'0','radius_right':str(right),'radial_exclusion_beyond_right':str(right),'complete':not pending,'precision_bits':ctx.prec,'fresh_root_replay':replay,'root_source_sha256':hashlib.sha256(SRC.read_bytes()).hexdigest(),'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'rejected_cells':rejected,'rank_tests':rank_tests,'radial_tests':radial_tests,'phase_cases':phase_cases,'bessel_pairs':bessel_pairs,'elapsed_seconds':time.time()-begun,'pending_cells':[[str(a),str(b)] for a,b in pending],'cells':cells}
        (HERE/'global_ranks_certificate.json').write_text(json.dumps(out,indent=2)+'\n')
        return out
    while pending:
        a,b=pending.pop();proposals=[];radial=[];disk=[];failed=False
        # Use only exact elementary r>=j/(j+1) exclusion, no pi evaluation.
        for j in range(4,cap+1):
            if a>=Q(j,j+1):radial.append(j);continue
            E=Q(4*j)/(1-b*b);F=Q(4*j)*a*a/(1-a*a)
            ou=bisect.bisect_right(lower,E);il=bisect.bisect_right(upper,F);need=ou-il-j+1
            if need<=0:disk.append(j);continue
            if F==0:failed=True;break
            c,gain=propose(E,F)
            if gain<need:failed=True;break
            proposals.append((j,E,F,ou,il,need,c))
        if failed:
            rejected+=1
            assert b-a>Q(1,10**10),('stalled',a,b,j)
            mid=(a+b)/2;pending.extend([(mid,b),(a,mid)]);continue
        rows=[]
        for j,E,F,ou,il,need,c in proposals:
            qo,oo=phase_count(E,c);qi,ii=phase_count(F,c)
            assert qi-qo>=need,(a,b,j,need,qi-qo)
            rows.append({'rank':j,'disk_outer_upper':ou,'disk_inner_lower':il,'required_gain':need,'certified_gain':qi-qo,'outer_phase':oo,'inner_phase':ii})
            bessel_pairs+=oo['M']+ii['M']+2
        assert sorted(radial+disk+[v['rank'] for v in rows])==list(range(4,cap+1))
        cells.append({'left':str(a),'right':str(b),'radial_ranks':radial,'disk_ranks':disk,'phase_cases':rows})
        phase_cases+=len(rows);rank_tests+=cap-3;radial_tests+=len(radial)
        if len(cells)%25==0:print('cells',len(cells),'covered up to',float(b),'phase',phase_cases,'pairs',bessel_pairs,'seconds',round(time.time()-begun,1),flush=True)
        if len(cells)%100==0:save()
    assert cells[0]['left']=='0' and cells[-1]['right']==str(right)
    assert all(x['right']==y['left'] for x,y in zip(cells,cells[1:]))
    out=save();print(json.dumps({k:v for k,v in out.items() if k not in ('cells','pending_cells')},indent=2),flush=True)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--cap',type=int,default=64);a=p.parse_args();run(a.cap)
