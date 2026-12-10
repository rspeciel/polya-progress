#!/usr/bin/env python3
"""Check exact cover topology and every stored rank/phase-count bookkeeping step.
This does not repeat the Arb Bessel evaluations; those are execution certificates.
"""
import json,hashlib,bisect
from pathlib import Path
from fractions import Fraction
from flint import arb
HERE=Path(__file__).resolve().parent
SRC=HERE.parents[1]/'2026-10-14-eccentric-annuli-baseline/computations/certified_disk_screen_wide.json'
base=json.loads(SRC.read_text());root_hash=hashlib.sha256(SRC.read_bytes()).hexdigest()
lo=sorted([Fraction(z['lo'])**2 for z in base['root_brackets'] for _ in range(z['multiplicity'])]);hi=sorted([Fraction(z['hi'])**2 for z in base['root_brackets'] for _ in range(z['multiplicity'])])
results=[]
for name,expected_left,target_right,cap in [('radius_cover_4_5_certified.json',Fraction(2,5),Fraction(4,5),2000),('radius_cover_9_10_certified.json',Fraction(4,5),Fraction(17,20),512)]:
    path=HERE/name
    d=json.loads(path.read_text());assert d['root_receipt_sha256']==root_hash
    assert d['script_sha256']==hashlib.sha256((HERE/'certify_radius_cover.py').read_bytes()).hexdigest()
    assert d['phase_script_sha256']==hashlib.sha256((HERE/'certify_phase_screen.py').read_bytes()).hexdigest()
    assert d['cap']==cap
    end=expected_left;cells=0;phasetests=0;besselpairs=0;minmargin=cap
    for cell in d['cells']:
        a,b=Fraction(cell['left']),Fraction(cell['right']);assert a==end and a<b
        if b>target_right:break
        recs={z['rank']:z for z in cell['phase_cases']};assert len(recs)==len(cell['phase_cases'])
        for j in range(3,cap+1):
            E=Fraction(4*j)/(1-b*b);F=Fraction(4*j)*a*a/(1-a*a)
            ou=bisect.bisect_right(lo,E);il=bisect.bisect_right(hi,F)
            gain=0
            if j in recs:
                z=recs[j];assert z['outer_disk_upper']==ou and z['inner_disk_lower']==il
                assert z['needed']==ou-il-j+1
                counts=[]
                for p,V in [(z['outer_phase'],E),(z['inner_phase'],F)]:
                    assert Fraction(p['E'])==V and p['c']==z['threshold']
                    M=p['M'];assert Fraction(M*M)>V
                    plus=p['positive_orders'];minus=p['negative_orders']
                    assert sorted(plus+minus)==list(range(M+1))
                    assert len(set(plus+minus))==M+1 and M in minus
                    assert arb(p['tail_phase_minus_c'])<0
                    counts.append(sum(1 if m==0 else 2 for m in plus));besselpairs+=M+1
                gain=counts[1]-counts[0]
                assert gain==z['gain'] and gain>=z['needed']
                phasetests+=1
            assert ou-il-gain<=j-1,(a,b,j)
            minmargin=min(minmargin,j-(ou-il-gain))
        end=b;cells+=1
    assert end==target_right,(name,end,target_right)
    results.append({'source_receipt':name,'source_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'receipt_complete_for_requested_range':d['complete'],'reviewed_left':str(expected_left),'reviewed_right':str(target_right),'rank_cap':cap,'cells':cells,'rank_tests':cells*(cap-2),'phase_cases':phasetests,'bessel_pairs_in_reviewed_prefix':besselpairs,'minimum_rank_minus_upper_count':minmargin,'checks':'exact contiguous closed radius coverage; all rank tests; exact energy/count bookkeeping; stored phase signs partition; analytic tail trigger. Does not rerun Arb phase evaluations.'})
    print(results[-1])
out={'status':'reviewed complete theorem ranges, including a complete prefix of explicitly partial larger request','root_receipt_sha256':root_hash,'root_prefix_replay_sha256':hashlib.sha256((HERE/'root_prefix_replay.json').read_bytes()).hexdigest(),'results':results,'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
(HERE/'radius_cover_review.json').write_text(json.dumps(out,indent=2)+'\n')
