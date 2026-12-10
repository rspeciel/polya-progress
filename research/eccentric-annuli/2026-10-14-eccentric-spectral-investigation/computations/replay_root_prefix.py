#!/usr/bin/env python3
"""Independently check the imported wide disk-root receipt below frequency160."""
from pathlib import Path
from fractions import Fraction
import json,hashlib,time
from flint import arb,ctx
ctx.prec=192
HERE=Path(__file__).resolve().parent
SRC=HERE.parents[1]/'2026-10-14-eccentric-annuli-baseline/computations/certified_disk_screen_wide.json'
data=json.loads(SRC.read_text());T=160;started=time.time();checked=0;brackets=0

def sg(m,x):
    global checked
    q=arb(x).bessel_j(m);checked+=1
    assert q>0 or q<0,(m,x,str(q))
    return 1 if q>0 else -1

for m in range(T):
    roots=[z for z in data['root_brackets'] if z['m']==m and z['hi']<T]
    assert all(not(z['lo']<=T<=z['hi']) for z in data['root_brackets'] if z['m']==m)
    start=2. if m==0 else (.5 if m==1 else float(m-1))
    xs=[start]
    while xs[-1]<T:xs.append(min(T,xs[-1]+2))
    ss=[sg(m,x) for x in xs];assert ss[0]==1
    crossings=[(a,b,u,v) for a,b,u,v in zip(xs[:-1],xs[1:],ss[:-1],ss[1:]) if u!=v]
    assert len(crossings)==len(roots),(m,len(crossings),len(roots))
    for j,((a,b,u,v),z) in enumerate(zip(crossings,roots),1):
        assert a<=z['lo']<z['hi']<=b
        assert z['n']==j and z['multiplicity']==(1 if m==0 else 2)
        assert sg(m,z['lo'])==u and sg(m,z['hi'])==v
        brackets+=1
out={'status':'every width-two Sturm grid and imported root bracket below160 checked independently; completeness uses the stated turning-point/Sturm lemma','frequency_cutoff':T,'precision_bits':192,'bessel_signs_checked':checked,'root_brackets_checked':brackets,'source_sha256':hashlib.sha256(SRC.read_bytes()).hexdigest(),'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'elapsed_seconds':time.time()-started}
(HERE/'root_prefix_replay.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
