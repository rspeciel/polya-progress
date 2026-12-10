#!/usr/bin/env python3
"""Independent bounded-box enumeration of every saved changed-candidate mode."""
from fractions import Fraction as F
from pathlib import Path
import json
HERE=Path(__file__).resolve().parent
SOURCE=HERE.parent/'changed_candidate_check.json'
specs={'strip_DD':(F(4),F(1),1,1),'chamber_DD':(F(3,5),F(2,5),1,1),'neck_DD':(F(1,5),F(1,10),1,1),'strip_DN':(F(4),F(1),F(1,2),0),'chamber_DN':(F(3,5),F(2,5),F(1,2),0),'neck_NN':(F(1,5),F(1,10),0,0),'filled_strip_DN':(F(4),F(11,10),F(1,2),0),'down_filled_chamber_DN':(F(3,5),F(1,2),F(1,2),0)}
saved=json.loads(SOURCE.read_text()); counts={}
for name,(w,h,shift,label_shift) in specs.items():
    assert F(50,1)**2/w**2>27 and (F(20)+shift)**2/h**2>27
    rows={(p,q+label_shift,str(F(p*p)/w**2+(F(q)+shift)**2/h**2)) for p in range(1,50) for q in range(20) if F(p*p)/w**2+(F(q)+shift)**2/h**2<=27}
    assert all(F(v)!=27 for p,q,v in rows)
    assert rows=={tuple(x) for x in saved['full_modes_per_piece'][name]},name
    counts[name]=len(rows)
assert counts['strip_DN']+4*counts['down_filled_chamber_DN']==102
assert F(16)*(F(1,5)-F(1,375))-F(4,239)>F(25,8)
assert F(864,25)*F(25,8)==108
out={'status':'Independent rational inclusive enumeration matches every saved strict-mode table; no equality modes','counts':counts,'decisive_upper_count':102,'budget_strictly_greater_than':108,'tail_bounds':'p>=50 and q>=20 individually exceed27 for every listed rectangle; monotonicity exhaustive','comparison_geometry':'Complete domain inclusion and mixed-form proof independently checked by constructor in STRATEGY_RECOMMENDATION.md; root reviewed all arithmetic'}
(HERE/'changed_independent.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out))
