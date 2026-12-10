"""Rigorous obstruction to common-phase averaging at a rank-four threshold."""
from pathlib import Path
from fractions import Fraction
import hashlib,json,bisect
from flint import arb,ctx
ctx.prec=192
HERE=Path(__file__).resolve().parent
BASE=HERE.parents[1]/'2026-10-14-eccentric-annuli-baseline/computations/certified_disk_screen_wide.json'
def arbf(x):
 x=Fraction(x);return arb(x.numerator)/x.denominator
j=4;r=Fraction(63,100);E=Fraction(4*j)/(1-r*r);F=r*r*E
x=arbf(E).sqrt();y=arbf(F).sqrt();M=8
assert Fraction(M*M)>E
root_data=json.loads(BASE.read_text())
lower=sorted(Fraction(z['lo'])**2 for z in root_data['root_brackets'] for _ in range(z['multiplicity']))
upper=sorted(Fraction(z['hi'])**2 for z in root_data['root_brackets'] for _ in range(z['multiplicity']))
Dx=bisect.bisect_right(lower,E);Dy=bisect.bisect_right(lower,F)
assert Dx==bisect.bisect_right(upper,E)==5
assert Dy==bisect.bisect_right(upper,F)==1
part=arb(Dx-Dy);details=[]
for m in range(M+1):
 Jx=x.bessel_j(m);Jy=y.bessel_j(m)
 assert Jx>0 or Jx<0
 assert Jy>0 or Jy<0
 qx=x.bessel_y(m)/Jx;qy=y.bessel_y(m)/Jy
 delta=(qx.atan()-qy.atan())/arb.pi()
 part+=(1 if m==0 else 2)*delta
 details.append({'order':m,'outer_ratio':str(qx),'inner_ratio':str(qy),'fractional_phase_difference':str(delta)})
assert part>j
# A separate exact common threshold closes this particular rank, proving this is only an averaging obstruction.
c=Fraction(1)
Qx=sum((1 if m==0 else 2) for m in range(M+1) if x.bessel_y(m)/x.bessel_j(m)>arbf(c))
Qy=sum((1 if m==0 else 2) for m in range(M+1) if y.bessel_y(m)/y.bessel_j(m)>arbf(c))
for arg in [x,y]:
 for m in range(M+1):
  v=arg.bessel_y(m)/arg.bessel_j(m)-arbf(c)
  assert v>0 or v<0
 assert arg.bessel_y(M)/arg.bessel_j(M)<arbf(c)
assert Dx-Dy+Qx-Qy==3
result={'status':'rigorous Arb phase enclosures; disk counts imported from separately audited root receipt','rank':j,'radius':str(r),'outer_energy':str(E),'inner_energy':str(F),'outer_disk_count':Dx,'inner_disk_count':Dy,'partial_average_lower_bound':str(part),'cutoff':M,'averaging_explanation':'Integral_0^1 sum_m(floor(b_m(x)+eta)-floor(b_m(y)+eta)) d eta = sum_m (b_m(x)-b_m(y)); Tonelli applies because each difference is nonnegative. Orders m>=9>x have no J poles and positive continuous phase derivative, hence omitted terms are positive. The displayed partial sum therefore gives a strict lower bound on the full average.','successful_common_threshold':str(c),'outer_Q':Qx,'inner_Q':Qy,'certified_optimized_upper_bound':3,'phase_details':details,'source_root_receipt_sha256':hashlib.sha256(BASE.read_bytes()).hexdigest(),'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
(HERE/'average_obstruction.json').write_text(json.dumps(result,indent=2)+'\n')
print('partial average >',part,'; exact threshold count',Dx-Dy+Qx-Qy)
