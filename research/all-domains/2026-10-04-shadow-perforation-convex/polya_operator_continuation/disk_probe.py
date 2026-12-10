"""Floating diagnostics only; exact disk formulas, numerical Bessel zeros."""
import json
from pathlib import Path
import numpy as np
from scipy.special import jn_zeros

RMAX=250.0
rows=[]
for n in range(int(RMAX)+1):
    roots=jn_zeros(n, int(RMAX/np.pi)+5)
    for z in roots[roots<=RMAX]:
        E=float(z*z)
        multiplicity=1 if n==0 else 2
        p=4/E if n==0 else 2*(n+1)/E
        h=4*p/E
        rows.append((E,n,multiplicity,p,h))
rows.sort()
k=S=P=cut=0.0
out=[]
for E,n,m,p,h in rows:
    k+=m;S+=m*E;P+=m*p;cut+=m*h
    shadow=1-cut
    out.append(dict(E=E,k=int(k),r=S/(k*E),shadow=shadow,
                    P=P,tail_ratio=E*shadow/P,
                    linear_ratio=E*shadow/(k*(2*S/(k*E)-1))
                        if 2*S>k*E else None))
res={"RMAX":RMAX,"cuts":len(out),"last_rank":out[-1]['k'],
     "minimum_tail_ratio":min(out,key=lambda x:x['tail_ratio']),
     "first_10":out[:10]}
Path(__file__).with_name('disk_probe.json').write_text(json.dumps(res,indent=2))
print(json.dumps(res,indent=2))
