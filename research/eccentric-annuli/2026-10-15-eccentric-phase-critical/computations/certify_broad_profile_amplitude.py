#!/usr/bin/env python3
"""Certify the complete leading polygon amplitude for a fixed cubic profile.
This is not a certified finite-frequency Bessel remainder estimate.
"""
import json,hashlib
from pathlib import Path
from flint import arb,ctx
ctx.prec=256
HERE=Path(__file__).resolve().parent
pi=arb.pi();H=arb(3);alpha=arb(3)/10;R=H/(H*H+4).sqrt();N=128
total=arb(0);terms=[]
for n in range(2,N+1):
    term=arb(0)
    for ell in range(1,n//2+1):
        angle=pi*ell/n;u=angle.cos();v=(u-1+alpha)/alpha
        if v<0:continue
        assert v>0 and v<1
        h=H*v*v*(3-2*v);r=h/(h*h+4).sqrt()
        amplitude=(1 if 2*ell==n else 2)*(pi*angle.sin()/n).sqrt()
        term+=amplitude*r**n/(pi*n)
    total+=term;terms.append(str(term))
tail=R**(N+1)/((1-R)*(pi*(N+1)).sqrt())
upper=total+tail;c=2*(H/2).atan()/pi-arb(1)/2
assert upper<arb(3)/100
assert c>arb(3)/25
assert 2*upper/c<arb(1)/2
out=dict(status='rigorous interval enclosure of the leading orbit-amplitude series; no finite-frequency remainder certificate',
    producer_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),precision_bits=ctx.prec,
    H='3',alpha='3/10',harmonics=N,partial_sum=str(total),tail_upper_bound=str(tail),
    full_sum_upper_bound=str(upper),boundary_coefficient=str(c),sufficient_scale_upper_bound=str(2*upper/c),
    proved_comparisons=['P < 3/100','c > 3/25','2P/c < 1/2'],harmonic_terms=terms)
(HERE/'broad_profile_amplitude_certificate.json').write_text(json.dumps(out,indent=2)+'\n')
print('P',total,'tail',tail,'2P/c',2*upper/c)
