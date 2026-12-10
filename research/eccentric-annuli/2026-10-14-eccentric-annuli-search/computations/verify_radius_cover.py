#!/usr/bin/env python3
"""Independent exact-arithmetic checker for every saved radius-cover cell."""
from pathlib import Path
from fractions import Fraction
from bisect import bisect_right
import json,hashlib,time
here=Path(__file__).resolve().parent
owner=here.parents[1]/'2026-10-14-eccentric-annuli-baseline/computations'
catalogfile=owner/'certified_disk_screen_core.json'
coverfile=owner/'certified_radius_cover.json'
catalog=json.loads(catalogfile.read_text());cover=json.loads(coverfile.read_text())
assert hashlib.sha256(catalogfile.read_bytes()).hexdigest()==cover['root_catalog_sha256']
assert not cover['unresolved_boxes']
lo=[];hi=[]
for root in catalog['root_brackets']:
    lo.extend([Fraction(root['lo'])**2]*root['multiplicity'])
    hi.extend([Fraction(root['hi'])**2]*root['multiplicity'])
lo.sort();hi.sort()
cells=sorted(cover['accepted_boxes'],key=lambda x:Fraction(x['a']))
endpoint=Fraction(0);checks=0;start=time.time()
for cell in cells:
    a,b=Fraction(cell['a']),Fraction(cell['b'])
    assert a==endpoint and b>a
    endpoint=b
    for k in range(1,cover['cap']+1):
        Eouter=4*k/(1-b*b);Einner=4*k*a*a/(1-a*a)
        assert Eouter < catalog['frequency_cutoff']**2
        ou=bisect_right(lo,Eouter);il=bisect_right(hi,Einner)
        assert ou<=cell['outer_upper_counts'][k-1]
        assert il>=cell['inner_lower_counts'][k-1]
        assert ou-il<=k-1
        checks+=1
assert endpoint==Fraction(2,5)
receipt={'status':'every saved cell independently checked by exact rational arithmetic',
         'interval':['0','2/5'],'rank_cap':cover['cap'],'cells':len(cells),
         'rank_box_comparisons':checks,'root_catalog_sha256':cover['root_catalog_sha256'],
         'cover_sha256':hashlib.sha256(coverfile.read_bytes()).hexdigest(),
         'elapsed_seconds':time.time()-start}
(here/'radius_cover_verification.json').write_text(json.dumps(receipt,indent=2)+'\n')
print(json.dumps(receipt),flush=True)
