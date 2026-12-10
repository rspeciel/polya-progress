#!/usr/bin/env python3
"""Exact radius cover from monotone Bessel cylinder-function counts F_c=D+Q."""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):os.environ[name]='1'
import sys,json,hashlib,bisect,math,time,argparse
from pathlib import Path
from fractions import Fraction
import certify_phase_screen as ph
HERE=Path(__file__).resolve().parent


def run(left,right,cap,certify):
    base=json.loads(ph.INPUT.read_text());roots=base['root_brackets']
    lower=sorted([Fraction(z['lo'])**2 for z in roots for _ in range(z['multiplicity'])])
    upper=sorted([Fraction(z['hi'])**2 for z in roots for _ in range(z['multiplicity'])])
    assert Fraction(base['frequency_cutoff']**2)>4*cap/(1-right*right)
    result=[];pending=[(left,right)];rejected=0;npairs=0;phasecases=0
    t0=time.time()
    while pending:
        a,b=pending.pop();proposals=[];failure=None
        for rank in range(3,cap+1):
            E=Fraction(4*rank)/(1-b*b);F=Fraction(4*rank)*a*a/(1-a*a)
            ou=bisect.bisect_right(lower,E);il=bisect.bisect_right(upper,F)
            need=ou-il-rank+1
            if need<=0:continue
            c,g=ph.proposer(math.sqrt(float(E)),math.sqrt(float(F)))
            if g<need:
                failure=(rank,need,g);break
            proposals.append({'rank':rank,'Eouter':E,'Einner':F,'outer_disk_upper':ou,'inner_disk_lower':il,'threshold':c,'needed':need})
        if failure:
            rejected+=1
            if b-a<Fraction(1,10**8):raise ArithmeticError(('coverage stalled',a,b,failure))
            mid=(a+b)/2;pending.extend([(mid,b),(a,mid)]);continue
        rows=[]
        for v in proposals:
            c=v.pop('threshold');E=v.pop('Eouter');F=v.pop('Einner')
            if certify:
                qo,ro=ph.qcount(E,c);qi,ri=ph.qcount(F,c);gain=qi-qo
                assert gain>=v['needed'],(a,b,v,gain)
                npairs+=ro['M']+ri['M']+2
                v.update({'threshold':str(c),'gain':gain,'outer_phase':ro,'inner_phase':ri})
            else:
                v.update({'threshold':str(c),'Eouter':str(E),'Einner':str(F)})
            rows.append(v)
        phasecases+=len(rows)
        result.append({'left':str(a),'right':str(b),'cap':cap,'phase_cases':rows,'other_ranks':'ranks1and2 universal FK/Krahn-Szego; ranks3..cap not listed pass exact disk endpoint count'})
        print(str(a),str(b),'phase',len(rows),'cells',len(result),'time',round(time.time()-t0,1),flush=True)
        # A progressive durable receipt makes completed regions available.
        out={'status':'Arb certified radius cells' if certify else 'floating phase diagnostic for candidate cover','cap':cap,'requested_left':str(left),'requested_right':str(right),'complete':not pending,'pending_cells':[[str(x),str(y)] for x,y in pending],'root_receipt_sha256':hashlib.sha256(ph.INPUT.read_bytes()).hexdigest(),'phase_script_sha256':hashlib.sha256((HERE/'certify_phase_screen.py').read_bytes()).hexdigest(),'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'bessel_pairs':npairs,'phase_cases':phasecases,'rejected_cells':rejected,'elapsed_seconds':time.time()-t0,'cells':result}
        name='radius_cover_'+str(right).replace('/','_')+('_certified' if certify else '_diagnostic')+'.json'
        (HERE/name).write_text(json.dumps(out,indent=2)+'\n')
    assert result[0]['left']==str(left) and result[-1]['right']==str(right)
    for x,y in zip(result,result[1:]):assert x['right']==y['left']
    return out
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--left',default='2/5');p.add_argument('--right',default='4/5');p.add_argument('--cap',type=int,default=2000);p.add_argument('--diagnostic',action='store_true');a=p.parse_args()
    run(Fraction(a.left),Fraction(a.right),a.cap,not a.diagnostic)
