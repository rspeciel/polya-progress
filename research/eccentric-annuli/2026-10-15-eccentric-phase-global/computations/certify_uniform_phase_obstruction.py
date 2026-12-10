#!/usr/bin/env python3
"""Certify that the uniform common-phase average exceeds j at j=4,r=3/4.
This obstructs only an unweighted averaging proof, not the optimized criterion.
"""
from pathlib import Path
from fractions import Fraction as Q
import json, hashlib
from flint import arb,ctx
ctx.prec=192
HERE=Path(__file__).resolve().parent
SRC=HERE.parents[1]/'2026-10-14-eccentric-annuli-baseline/computations/certified_disk_screen_wide.json'
def A(q):
 q=Q(q);return arb(q.numerator)/q.denominator
E=Q(256,7);F=Q(144,7);k=A(E).sqrt();mu=A(F).sqrt();rows=[];total=arb(0)
roots=json.loads(SRC.read_text())['root_brackets']
for m in range(11):
 rr=[z for z in roots if z['m']==m]
 def n(E):
  lo=sum(Q(z['lo'])**2<=E for z in rr);hi=sum(Q(z['hi'])**2<=E for z in rr)
  assert lo==hi
  return lo
 nk,nmu=n(E),n(F)
 Jo,Jy=k.bessel_j(m),mu.bessel_j(m)
 assert (Jo>0 or Jo<0) and (Jy>0 or Jy<0)
 qout=k.bessel_y(m)/Jo;qin=mu.bessel_y(m)/Jy
 delta=arb(nk-nmu)+(qout.atan()-qin.atan())/arb.pi()
 assert delta>0
 weight=1 if m==0 else 2;total+=weight*delta
 rows.append({'order':m,'outer_J_count':nk,'inner_J_count':nmu,'phase_increment':str(delta),'multiplicity':weight})
assert total>A(Q(4756,1000))
out={'status':'Arb certified lower bound for uniform phase average; omitted phase increments are positive by Wronskian monotonicity','rank':4,'radius':'3/4','outer_energy':str(E),'inner_energy':str(F),'orders':rows,'finite_sum':str(total),'strict_lower_bound':'1189/250','precision_bits':ctx.prec,'source_sha256':hashlib.sha256(SRC.read_bytes()).hexdigest(),'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
(HERE/'uniform_phase_obstruction.json').write_text(json.dumps(out,indent=2)+'\n')
print(total)
