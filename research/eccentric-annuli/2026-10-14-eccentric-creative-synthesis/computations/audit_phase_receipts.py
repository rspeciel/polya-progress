#!/usr/bin/env python3
"""Independent exact coverage/count audit, not a second Bessel-phase replay.

Checks every cell/rank against disk roots freshly validated by our own
small-radius checker, every saved phase index, all joins and source hashes.
The phase signs themselves remain the other checker's Arb evaluations.
"""
from pathlib import Path
from fractions import Fraction as F
from bisect import bisect_right
import hashlib,json,time
from flint import arb

HERE=Path(__file__).resolve().parent
RESEARCH=HERE.parents[1]
SPECTRAL=RESEARCH/'2026-10-14-eccentric-spectral-investigation'/'computations'
CATALOG=RESEARCH/'2026-10-14-eccentric-annuli-baseline'/'computations'/'certified_disk_screen_wide.json'

def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    start=time.time();own=json.loads((HERE/'small_radius_certificate.json').read_text())
    assert own['status']=='passed' and own['catalog_sha256']==digest(CATALOG)
    roots=[q for q in json.loads(CATALOG.read_text())['root_brackets'] if F(q['hi'])<512]
    lo=sorted(F(q['lo'])**2 for q in roots for _ in range(q['multiplicity']))
    hi=sorted(F(q['hi'])**2 for q in roots for _ in range(q['multiplicity']))
    summaries=[]
    for name,left,right,cap in [('radius_cover_4_5_certified.json',F(2,5),F(4,5),2000),
                              ('radius_cover_9_10_certified.json',F(4,5),F(17,20),512)]:
        path=SPECTRAL/name;data=json.loads(path.read_text())
        assert data['root_receipt_sha256']==digest(CATALOG)
        assert data['phase_script_sha256']==digest(SPECTRAL/'certify_phase_screen.py')
        assert data['script_sha256']==digest(SPECTRAL/'certify_radius_cover.py')
        assert data['cap']==cap
        cells=[c for c in data['cells'] if F(c['left'])>=left and F(c['right'])<=right]
        assert F(cells[0]['left'])==left and F(cells[-1]['right'])==right
        assert all(F(a['right'])==F(b['left']) for a,b in zip(cells,cells[1:]))
        phases=0;checks=0
        for cell in cells:
            a,b=F(cell['left']),F(cell['right']);assert a<b
            rows={v['rank']:v for v in cell['phase_cases']}
            assert len(rows)==len(cell['phase_cases']) and set(rows)<=set(range(3,cap+1))
            for j in range(3,cap+1):
                E=4*j/(1-b*b);H=4*j*a*a/(1-a*a)
                assert E<512**2
                outer=bisect_right(lo,E);inner=bisect_right(hi,H)
                needed=outer-inner-j+1
                if j not in rows:
                    assert needed<=0
                else:
                    row=rows[j];assert row['needed']==needed
                    assert row['outer_disk_upper']==outer and row['inner_disk_lower']==inner
                    counts=[]
                    for key,energy in [('outer_phase',E),('inner_phase',H)]:
                        p=row[key];M=p['M'];assert F(p['E'])==energy
                        assert F(p['c'])==F(row['threshold'])
                        assert M*M>energy
                        positive=p['positive_orders'];negative=p['negative_orders']
                        assert sorted(positive+negative)==list(range(M+1))
                        assert M in negative and arb(p['tail_phase_minus_c'])<0
                        counts.append(sum(1 if m==0 else 2 for m in positive))
                    gain=counts[1]-counts[0]
                    assert gain==row['gain'] and gain>=needed
                    assert outer-inner-gain<=j-1
                    phases+=1
                checks+=1
        summaries.append({'file':name,'receipt_sha256':digest(path),
            'verified_interval':[str(left),str(right)],'rank_cap':cap,
            'contiguous_cells':len(cells),'exact_cell_rank_checks':checks,
            'phase_cases_checked':phases,'source_receipt_complete':data['complete'],
            'ranks_one_and_two':'external Faber-Krahn and Krahn-Szego inequalities'})
    out={'status':'passed','scope':'independent exact joins, disk counts and saved phase-index consistency; no second phase-sign evaluation',
         'catalog_sha256':digest(CATALOG),'validated_root_replay_sha256':digest(HERE/'small_radius_certificate.json'),
         'script_sha256':digest(Path(__file__)),'covers':summaries,'elapsed_seconds':time.time()-start}
    (HERE/'phase_receipt_audit.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))

if __name__=='__main__':main()
