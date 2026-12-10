"""Gapless disk-count envelopes, with exact rational endpoint checks.

Usage: start stop upper_slope lower_slope lower_constant [max_step] [backend]
Use `none` for an omitted upper or lower condition. All inputs are Fractions.
"""
import ctypes as C, time, sys, gzip, hashlib, math
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

BASE=Path(__file__).resolve().parent
S=2**20
start,stop=map(F,sys.argv[1:3])
U=None if sys.argv[3]=='none' else F(sys.argv[3])
V=None if sys.argv[4]=='none' else F(sys.argv[4])
constant=F(sys.argv[5]);maxstep=F(sys.argv[6]) if len(sys.argv)>6 else F(1,8)
backend=sys.argv[7] if len(sys.argv)>7 else 'fast'
direct=C.CDLL(str(BASE/'certification_disk.so'))
poly=C.CDLL(str(BASE/'certification_disk_poly.so'))
for lib,name in [(direct,'disk_bracket_fast'),(direct,'disk_bracket_sharp'),(poly,'disk_bracket_poly'),(poly,'disk_bracket_poly_coarse')]:
    getattr(lib,name).argtypes=[C.c_double,C.POINTER(C.c_long),C.POINTER(C.c_long)]
low,high=C.c_long(),C.c_long()
@lru_cache(maxsize=2**20)
def rawcounts(s):
    t=s/S
    assert int(t*S)==s
    if s==0:return 0,0
    fn={'poly':poly.disk_bracket_poly,'coarse':poly.disk_bracket_poly_coarse,'fast':direct.disk_bracket_fast}[backend]
    assert fn(t,C.byref(low),C.byref(high))==0
    return low.value,high.value
refined={}
def counts(s):return refined[s] if s in refined else rawcounts(s)
def sharpen(s):
    assert direct.disk_bracket_sharp(s/S,C.byref(low),C.byref(high))==0
    refined[s]=(low.value,high.value)
    return refined[s]

coeff=[x for x in [U,V,constant] if x is not None]
Q=math.lcm(2,*(x.denominator for x in coeff))
den=4*Q*S*S
UL=None if U is None else int(Q*(F(1,2)-U))
LL=None if V is None else int(Q*(F(1,2)+V))
LC=int(Q*constant)
a=int(start*S);final=int(stop*S);max_step=int(maxstep*S)
assert F(a,S)==start and F(final,S)==stop and F(max_step,S)==maxstep
# For positive t above 2(1/2+V), the comparison quadratics are increasing.
assert V is None or start>=2*(F(1,2)+V)
assert U is None or start>=max(0,2*(F(1,2)-U))
tag='_'.join(s.replace('/','-') for s in sys.argv[1:6])
path=str(BASE/('certification_disk_envelope_'+tag+'.csv.gz'))
out=gzip.open(path,'wt');out.write('left_units,right_units,D_lower_left,D_upper_right\n')
cells=trials=0;minstep=max_step;minslack=None;T=time.time();nextlog=float(start)+max(50,float(stop-start)/20)
positive=(-math.inf,None);negative=(-math.inf,None)
while a<final:
    dl,_=counts(a);step=min(max_step,final-a)
    while True:
        b=a+step;_,du=counts(b);trials+=1
        sl=None if LL is None else den*dl-(Q*b*b-4*LL*b*S-4*LC*S*S)
        su=None if UL is None else (Q*a*a-4*UL*a*S)-den*du
        good=(sl is None or sl>=0) and (su is None or su>=0)
        if good:
            out.write(f'{a},{b},{dl},{du}\n');cells+=1;minstep=min(minstep,step)
            ss=[v for v in [sl,su] if v is not None]
            minslack=min(ss) if minslack is None else min(minslack,*ss)
            pr=du/(b/S)-(b/S)/4+.5
            nr=(a/S)/4-.5-dl/(a/S)
            if pr>positive[0]:positive=(pr,b/S)
            if nr>negative[0]:negative=(nr,a/S)
            a=b;break
        if step<=S//64 and b/S<5000:
            changed=False
            if sl is not None and sl<0 and counts(a)[0]<counts(a)[1]:
                dl,_=sharpen(a);changed=True
            if su is not None and su<0 and counts(b)[0]<counts(b)[1]:
                _,du=sharpen(b);changed=True
            if changed:continue
        if step<=1:
            out.close();raise RuntimeError('Uncovered interval',a/S,b/S,counts(a),counts(b),sl,su)
        step//=2
    if a/S>=nextlog:
        out.flush();print('through',a/S,'cells',cells,'trials',trials,'nodes',rawcounts.cache_info().currsize,'minstep',minstep/S,'seconds',time.time()-T,flush=True)
        nextlog+=max(50,float(stop-start)/20)
out.close()
print('COMPLETE','range',[str(start),str(stop)],'upper',str(U),'lower',str(V),'constant',str(constant),'cells',cells,'trials',trials,'minstep',minstep/S,'refined',len(refined),'integer_slack',minslack,'seconds',time.time()-T,flush=True)
print('POINT_ENVELOPES','positive',positive,'negative',negative,flush=True)
print('certificate',path,'sha256',hashlib.sha256(open(path,'rb').read()).hexdigest(),flush=True)
