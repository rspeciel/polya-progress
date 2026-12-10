"""Closed dyadic rectangle certificate for every exact shell 20<=k<=200.

Prerequisites: residual mu>10, residual k-mu>13/10, and
B'(t)<=t/2+slope for t>=10. The default slope 3/5 is already certified.
Circle coordinates use directed MPFR and exact integer correlations.
"""
import ctypes as C, csv, gzip, hashlib, json, math, sys, time
from fractions import Fraction as F
from pathlib import Path
import numpy as np

BASE=Path(__file__).resolve().parent
assert C.sizeof(C.c_long)==8
S=2**20;BITS=20;Q=2**BITS;QQ=Q*Q
PI_NUM=3141592653589794;PI_DEN=10**15
slope=F(sys.argv[1]) if len(sys.argv)>1 else F(3,5)
START=F(sys.argv[2]) if len(sys.argv)>2 else F(20)
STOP=F(sys.argv[3]) if len(sys.argv)>3 else F(200)
step=S//8
assert START>=20 and STOP<=200 and START*8==int(START*8) and STOP*8==int(STOP*8)
quant=C.CDLL(str(BASE/'weighted_phase_quantize.so'))
quant.circular_phase_quantized.argtypes=[C.c_ulong,C.c_ulong,C.c_ulong,C.c_long,C.POINTER(C.c_long),C.POINTER(C.c_long)]
disk=C.CDLL(str(BASE/'certification_disk.so'))
disk.disk_bracket_sharp.argtypes=[C.c_double,C.POINTER(C.c_long),C.POINTER(C.c_long)]
node_path=str(BASE/'root_disk_width_nodes.csv.gz')
nodes=[]
with gzip.open(node_path,'rt') as f:
    for z in csv.DictReader(f):
        n,lo,hi=map(int,z.values());assert n==len(nodes);nodes.append((lo,hi))
point_cache={};count_cache={};refined=0;phase_calls=0
def counts(u):
    if u%(S//128)==0:return nodes[u//(S//128)]
    if u not in count_cache:
        lo=C.c_long();hi=C.c_long()
        assert disk.disk_bracket_sharp(u/S,C.byref(lo),C.byref(hi))==0
        count_cache[u]=(lo.value,hi.value)
    return count_cache[u]
def point(u):
    if u in point_cache:return point_cache[u]
    N=(u+S-1)//S+100
    ar=np.empty(N+1,dtype=np.int64);ai=np.empty(N+1,dtype=np.int64)
    rc=quant.circular_phase_quantized(u,S,N,BITS,ar.ctypes.data_as(C.POINTER(C.c_long)),ai.ctypes.data_as(C.POINTER(C.c_long)))
    assert rc==0,(u,S,N,rc)
    ar-=Q
    ar=np.r_[ar[:0:-1],ar];ai=np.r_[ai[:0:-1],ai]
    norm=int(ar@ar)+int(ai@ai)
    point_cache[u]=(ar,ai,norm,N)
    return point_cache[u]

def L_numerator(b,c):
    global phase_calls
    a,ai,na,_=point(b);v,vi,nv,_=point(c)
    nsum=len(a)+len(v)
    assert nsum*(4*Q)**2<2**63
    corr=np.correlate(a,v,'full')+np.correlate(ai,vi,'full')
    raw=na+nv-2*max(0,int(corr.max()))
    # Each complex coordinate has error<=2/Q; each omitted l1 tail<=2^-30.
    # | |z|²-|w|² | <=5|z-w| since |z|<=2, |w|<3.
    result=raw-10*nsum*Q-10*(QQ//2**30)
    phase_calls+=1
    return result

tag=f'{START}_{STOP}_slope_{slope}'.replace('/','-')
path=str(BASE/('certification_rectangles_'+tag+'.csv.gz'))
out=gzip.open(path,'wt');out.write('a_units,b_units,c_units,d_units,j_min,method,L_numerator\n')
accepted=[0,0,0,0];maxdepth=0;minmargin=None;worst=None;total=0
begin=time.time();area=0
budget_den=4*slope.denominator*S*S
def visit(a,b,c,d,depth):
    global maxdepth,minmargin,worst,total,area,refined
    assert a<b and c<d and c>=10*S
    maxdepth=max(maxdepth,depth)
    assert depth<30,(a,b,c,d)
    jmin=max(3,(a*a-d*d+4*S*S-1)//(4*S*S))
    jmax=(b*b-c*c)//(4*S*S)
    ln=0
    if jmin>jmax:method=0
    elif 10*(b-c)<=13*S:method=1
    elif counts(b)[1]-counts(c)[0]<jmin:method=2
    else:
        bn=slope.denominator*(b*b-c*c)+4*slope.numerator*(b-c)*S-budget_den*jmin
        if bn<0:method=3
        else:
            ln=L_numerator(b,c)
            margin_num=ln*budget_den*PI_DEN-3*PI_NUM*bn*QQ
            if margin_num>0:
                method=3
                margin=F(margin_num,QQ*budget_den*PI_DEN)
                if minmargin is None or margin<minmargin:minmargin=margin;worst=(a,b,c,d,jmin)
            else:
                refined+=1
                if (b-a)*b>=(d-c)*d:
                    m=(a+b)//2;visit(a,m,c,d,depth+1);visit(m,b,c,d,depth+1)
                else:
                    m=(c+d)//2;visit(a,b,c,m,depth+1);visit(a,b,m,d,depth+1)
                return
    out.write(f'{a},{b},{c},{d},{jmin},{method},{ln}\n')
    accepted[method]+=1;total+=1;area+=(b-a)*(d-c)

start_index=int(START*8);stop_index=int(STOP*8)
for i in range(start_index,stop_index):
    a=i*step;b=(i+1)*step
    # All mu<=10 are already excluded. The last retained cell extends
    # past b-13/10, and therefore covers the entire remaining residual.
    for j in range(80,i-9):
        visit(a,b,j*step,(j+1)*step,0)
    if (i+1)%40==0:
        out.flush();print('through',(i+1)/8,'accepted',accepted,'refined',refined,'phase_calls',phase_calls,'anchors',len(point_cache),'minmargin',None if minmargin is None else float(minmargin),'maxdepth',maxdepth,'seconds',time.time()-begin,flush=True)
out.close()
expected=sum(i-89 for i in range(start_index,stop_index))*step*step
assert area==expected
keys=sorted(point_cache);offsets=[0];re=[];im=[]
for u in keys:
    ar,ai,norm,N=point_cache[u];re.append(ar.astype(np.int32));im.append(ai.astype(np.int32));offsets.append(offsets[-1]+len(ar))
circlepath=str(BASE/('certification_circles_'+tag+'.npz'))
np.savez_compressed(circlepath,units=np.array(keys,dtype=np.int64),offsets=np.array(offsets,dtype=np.int64),real=np.concatenate(re),imag=np.concatenate(im),scale=S,bits=BITS,tail_numerator=1,tail_denominator=2**30)
summary=dict(range=[str(START),str(STOP)],scale=S,initial_step_units=step,slope=str(slope),accepted=accepted,total=total,refinements=refined,phase_calls=phase_calls,anchor_count=len(keys),maxdepth=maxdepth,minmargin=str(minmargin),worst=worst,area_units_squared=area,seconds=time.time()-begin,pi_upper=str(F(PI_NUM,PI_DEN)),cell_sha256=hashlib.sha256(open(path,'rb').read()).hexdigest(),circle_sha256=hashlib.sha256(open(circlepath,'rb').read()).hexdigest(),disk_node_sha256=hashlib.sha256(open(node_path,'rb').read()).hexdigest())
summarypath=str(BASE/('certification_rectangles_'+tag+'_summary.json'))
with open(summarypath,'w') as f:json.dump(summary,f,indent=2)
print('COMPLETE',json.dumps(summary),flush=True)
