"""Certify residual shell width on 200<=k<=500 by a running disk deficit.

For F(t)=t*t/4-D(t), every interval [a,b] has
  F(t)<=b*b/4-D_lower(a),  F(t)>=a*a/4-D_upper(b).
The exact integer prefix maximum therefore bounds F at every smaller
frequency, including eigenfrequency endpoints.  The target is
  D(k)-D(mu)<(k*k-mu*mu)/4
whenever mu<=k-(27*k/20-5)/(9*pi/5).
Only the explicit rational upper bound for pi and the directed FLPS
disk brackets are used in acceptance decisions.
"""
import ctypes as C
import gzip
import hashlib
import json
import time
from fractions import Fraction as Q
from pathlib import Path

BASE=Path(__file__).resolve().parent

S=128
START=200
STOP=500
PI_UP=Q(3141592653589794,10**15)
LIB=C.CDLL(str(BASE/'certification_disk.so'))
for name in ('disk_bracket_fast','disk_bracket_sharp'):
    getattr(LIB,name).argtypes=[C.c_double,C.POINTER(C.c_long),C.POINTER(C.c_long)]
    getattr(LIB,name).restype=C.c_int
lo=C.c_long();hi=C.c_long()
cnt=[(0,0)]
prefix=[0]
den=4*S*S
path=BASE/'root_disk_width_nodes.csv.gz'
begin=time.time()
with gzip.open(path,'wt') as f:
    f.write('frequency_units,D_lower,D_upper\n0,0,0\n')
    for n in range(1,STOP*S+1):
        t=n/S
        assert int(t*S)==n
        assert LIB.disk_bracket_fast(t,C.byref(lo),C.byref(hi))==0
        if lo.value!=hi.value:
            assert LIB.disk_bracket_sharp(t,C.byref(lo),C.byref(hi))==0
        assert 0<=lo.value<=hi.value
        cnt.append((lo.value,hi.value))
        prefix.append(max(prefix[-1],n*n-den*cnt[n-1][0]))
        f.write(f'{n},{lo.value},{hi.value}\n')
        if n%(50*S)==0:
            print('nodes_through',t,'seconds',time.time()-begin,flush=True)

minimum=None
bad=[]
for n in range(START*S,STOP*S):
    # mu at the right endpoint is an upper bound throughout this cell.
    b=Q(n+1,S)
    mu=(1-Q(3,4)/PI_UP)*b+Q(25,9)/PI_UP
    v=mu*S
    upper_index=(v.numerator+v.denominator-1)//v.denominator
    assert 0<=upper_index<=STOP*S
    lower_F=n*n-den*cnt[n+1][1]
    gap=lower_F-prefix[upper_index]
    if gap<=0:
        bad.append([n,n+1,upper_index,gap])
    if minimum is None or gap<minimum[0]:
        minimum=[gap,n,n+1,upper_index]
summary=dict(scale=S,outer_range=[START,STOP],pi_upper=str(PI_UP),
             node_count=len(cnt),cell_count=(STOP-START)*S,
             minimum_gap_scaled=minimum,denominator=den,
             failed_cells=bad,node_sha256=hashlib.sha256(open(path,'rb').read()).hexdigest())
with open(BASE/'root_disk_width_summary.json','w') as f:
    json.dump(summary,f,indent=2)
print('PASS' if not bad else 'INCOMPLETE',json.dumps({k:v for k,v in summary.items() if k!='failed_cells'}),
      'fail_count',len(bad),'seconds',time.time()-begin,flush=True)
assert not bad
