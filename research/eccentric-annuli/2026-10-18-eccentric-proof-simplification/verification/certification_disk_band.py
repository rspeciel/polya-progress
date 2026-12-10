import ctypes as C,time,json,sys,gzip,hashlib
from functools import lru_cache
from pathlib import Path
BASE=Path(__file__).resolve().parent
L=C.CDLL(str(BASE/'certification_disk.so'))
L.disk_bracket_fast.argtypes=[C.c_double,C.POINTER(C.c_long),C.POINTER(C.c_long)]
L.disk_bracket_sharp.argtypes=L.disk_bracket_fast.argtypes
S=1048576;enum=int(sys.argv[3]) if len(sys.argv)>3 else 1;eden=int(sys.argv[4]) if len(sys.argv)>4 else 20;den=4*eden*S*S
lo=C.c_long();hi=C.c_long()
@lru_cache(maxsize=1048576)
def rawcounts(s):
 t=s/S
 assert int(t*S)==s
 ok=L.disk_bracket_fast(t,C.byref(lo),C.byref(hi));assert ok==0
 return lo.value,hi.value
refined={}
def counts(s):return refined[s] if s in refined else rawcounts(s)
def sharpen(s):
 ok=L.disk_bracket_sharp(s/S,C.byref(lo),C.byref(hi));assert ok==0
 refined[s]=(lo.value,hi.value)
 return refined[s]
start=int(sys.argv[1]);stop=int(sys.argv[2]);a=start*S;final=stop*S
outpath=str(BASE/f'certification_disk_band_{start}_{stop}_eps_{enum}_{eden}.csv.gz')
out=gzip.open(outpath,'wt');out.write('left_units,right_units,D_lower_left,D_upper_right\n')
cells=0;trials=0;minstep=S//8;maxwidth=0;T=time.time();nextlog=start+100;minslack=None
while a<final:
 dl,_=counts(a);step=min(S//8,final-a)
 while 1:
  b=a+step;_,du=counts(b);trials+=1
  sl=den*dl-(eden*b*b-2*(eden+2*enum)*b*S)
  su=(eden*a*a-2*(eden-2*enum)*a*S)-den*du
  if sl>=0 and su>=0:
   out.write(f'{a},{b},{dl},{du}\n');cells+=1;minstep=min(minstep,step)
   # strictly positive slack isn't required for the disk band.
   minslack=min(sl,su) if minslack is None else min(minslack,sl,su)
   a=b
   break
  if step<=S//64:
   changed=False
   if sl<0 and counts(a)[0]<counts(a)[1]:
    dl,_=sharpen(a);changed=True
   if su<0 and counts(b)[0]<counts(b)[1]:
    _,du=sharpen(b);changed=True
   if changed:continue
  if step<=1:
   out.close();raise RuntimeError('Uncovered interval',a/S,b/S,counts(a),counts(b),sl,su)
  step//=2
 if a>=nextlog*S:
  out.flush();print('through',a/S,'cells',cells,'trials',trials,'nodes',rawcounts.cache_info().currsize,'minstep',minstep/S,'seconds',time.time()-T,flush=True);nextlog+=100
out.close()
print('COMPLETE',start,stop,'epsilon',enum/eden,'cells',cells,'trials',trials,'minstep',minstep/S,'refinednodes',len(refined),'mininteger_slack',minslack,'seconds',time.time()-T,flush=True)
print('certificate',outpath,'sha256',hashlib.sha256(open(outpath,'rb').read()).hexdigest(),flush=True)
