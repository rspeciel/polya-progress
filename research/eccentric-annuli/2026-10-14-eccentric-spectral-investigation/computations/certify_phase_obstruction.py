#!/usr/bin/env python3
"""Exact obstruction to universal weak common-phase shell bound, not to Polya."""
import json,hashlib,bisect
from pathlib import Path
from fractions import Fraction
from flint import arb,ctx
ctx.prec=160
HERE=Path(__file__).resolve().parent
E=Fraction(74,5);r=Fraction(17,25);F=r*r*E
X=(arb(E.numerator)/E.denominator).sqrt();Y=(arb(F.numerator)/F.denominator).sqrt()
M=5
outer=[(X.bessel_y(m)/X.bessel_j(m),m) for m in range(M+1)]
inner=[(Y.bessel_y(m)/Y.bessel_j(m),m) for m in range(M+1)]
outer=sorted(outer,key=lambda z:float(z[0].mid()));inner=sorted(inner,key=lambda z:float(z[0].mid()))
for vals in [outer,inner]:
    assert all(a[0]<b[0] for a,b in zip(vals,vals[1:]))
O=[z for z,m in outer for _ in range(1 if m==0 else 2)]
I=[z for z,m in inner for _ in range(1 if m==0 else 2)]
assert len(O)==len(I)==11
assert all(a<b for a,b in zip(I,O))
assert E<(M+1)**2
src=HERE.parents[1]/'2026-10-14-eccentric-annuli-baseline/computations/certified_disk_screen_wide.json'
d=json.loads(src.read_text())
lo=sorted([Fraction(z['lo'])**2 for z in d['root_brackets'] for _ in range(z['multiplicity'])]);hi=sorted([Fraction(z['hi'])**2 for z in d['root_brackets'] for _ in range(z['multiplicity'])])
assert bisect.bisect_right(lo,E)==bisect.bisect_right(hi,E)==3
assert bisect.bisect_right(lo,F)==bisect.bisect_right(hi,F)==1
out={'status':'certified obstruction to universal common-phase upper bound; not a domain counterexample','radius':str(r),'energy':str(E),'Weyl_term':str((1-r*r)*E/4),'disk_difference':2,'finite_order_cutoff':M,'sorted_inner_orders':[m for z,m in inner],'sorted_outer_orders':[m for z,m in outer],'sorted_inner_phases':[str(z) for z in I],'sorted_outer_phases':[str(z) for z in O],'pairwise_outer_minus_inner':[str(b-a) for a,b in zip(I,O)],'tail_argument':'For every m>=6>x, J_m stays positive on [y,x]; a_m increases with x, hence a_m(y)<a_m(x). Finite sorted dominance plus paired tails gives Q_y(c)<=Q_x(c) for every real c. For large c both are zero. Thus inf_c(F_c(x)-F_c(y))=2>Weyl_term.','root_receipt_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
(HERE/'phase_obstruction.json').write_text(json.dumps(out,indent=2)+'\n')
print(out['Weyl_term'],out['pairwise_outer_minus_inner'][-1])
