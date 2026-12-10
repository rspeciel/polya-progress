"""Independent exact audit of the saved closed-rectangle partition.

The MPFR circle generator and all-shift correlation algorithm have a
separate mathematical audit. Passing `recompute` also rechecks every
saved L numerator from the saved quantized circle arrays.
"""
import csv,gzip,json,sys,hashlib
from fractions import Fraction as F
from pathlib import Path
import numpy as np

tag=sys.argv[1] if len(sys.argv)>1 else '20_200_slope_3-5'
base=str(Path(__file__).resolve().parent)+'/'
p=base+'certification_rectangles_'+tag
with open(p+'_summary.json') as f:summary=json.load(f)
S=summary['scale'];step=summary['initial_step_units'];slope=F(summary['slope']);start,stop=map(F,summary['range'])
cellpath=p+'.csv.gz';circlepath=base+'certification_circles_'+tag+'.npz';nodepath=base+'root_disk_width_nodes.csv.gz'
assert hashlib.sha256(open(cellpath,'rb').read()).hexdigest()==summary['cell_sha256']
assert hashlib.sha256(open(circlepath,'rb').read()).hexdigest()==summary['circle_sha256']
assert hashlib.sha256(open(nodepath,'rb').read()).hexdigest()==summary['disk_node_sha256']
nodes=[]
with gzip.open(nodepath,'rt') as f:
    for q in csv.DictReader(f):
        n,l,h=map(int,q.values());assert n==len(nodes);nodes.append((l,h))
circles=np.load(circlepath);Q=2**int(circles['bits']);QQ=Q*Q
cache={}
for index,u in enumerate(circles['units']):
    lo=int(circles['offsets'][index]);hi=int(circles['offsets'][index+1]);r=circles['real'][lo:hi].astype(np.int64);im=circles['imag'][lo:hi].astype(np.int64)
    assert len(r)==2*((int(u)+S-1)//S+100)+1
    assert np.array_equal(r,r[::-1]) and np.array_equal(im,im[::-1])
    assert np.all((-2*Q<=r)&(r<=0)) and np.all((-Q<=im)&(im<=Q))
    cache[int(u)]=(r,im,int(r@r)+int(im@im))
recompute=len(sys.argv)>2 and sys.argv[2]=='recompute'
if recompute:
    import ctypes as C
    assert C.sizeof(C.c_long)==8
    quant=C.CDLL(base+'weighted_phase_quantize.so')
    quant.circular_phase_quantized.argtypes=[C.c_ulong,C.c_ulong,C.c_ulong,C.c_long,C.POINTER(C.c_long),C.POINTER(C.c_long)]
    for u,(ar,ai,norm) in cache.items():
        N=(u+S-1)//S+100
        r=np.empty(N+1,dtype=np.int64);im=np.empty(N+1,dtype=np.int64)
        assert quant.circular_phase_quantized(u,S,N,int(circles['bits']),r.ctypes.data_as(C.POINTER(C.c_long)),im.ctypes.data_as(C.POINTER(C.c_long)))==0
        r-=Q
        assert np.array_equal(np.r_[r[:0:-1],r],ar)
        assert np.array_equal(np.r_[im[:0:-1],im],ai)
    print('PASS all directed MPFR circle enclosures',len(cache),'anchors',flush=True)
methods=[0]*4;roots=0;minimum=None;max_leaves=0;previous=None;leaves=[]
first_i=int(start*8);last_i=int(stop*8);expected=(first_i,80)

def check_root(key,rects):
    global roots,expected,max_leaves
    assert key==expected,(key,expected)
    i,j=key;a0=i*step;b0=(i+1)*step;c0=j*step;d0=(j+1)*step
    xs=sorted(set([a0,b0]+[v for r in rects for v in r[:2]]))
    for x,y in zip(xs,xs[1:]):
        assert a0<=x<y<=b0
        segments=sorted((c,d) for a,b,c,d in rects if a<=x and y<=b)
        end=c0
        for c,d in segments:assert c==end and c<d;end=d
        assert end==d0,(key,x,y,segments)
    roots+=1;max_leaves=max(max_leaves,len(rects))
    expected=(i,j+1) if j+1<=i-10 else (i+1,80)

with gzip.open(cellpath,'rt') as f:
    for row in csv.DictReader(f):
        a,b,c,d,j,method,ln=map(int,row.values())
        assert a<b and c<d and c>=10*S
        assert a//step==(b-1)//step and c//step==(d-1)//step
        key=(a//step,c//step)
        if previous is not None and key!=previous:check_root(previous,leaves);leaves=[]
        previous=key;leaves.append((a,b,c,d))
        jj=max(3,-(-(a*a-d*d)//(4*S*S)))
        assert j==jj
        maximum=(b*b-c*c)//(4*S*S)
        if method==0:assert j>maximum
        elif method==1:assert 10*(b-c)<=13*S
        elif method==2:
            assert b%(S//128)==0 and c%(S//128)==0
            assert nodes[b//(S//128)][1]-nodes[c//(S//128)][0]<j
        elif method==3:
            # A separate exact rational expression checks the stored comparison.
            budget=F(b*b-c*c,4*S*S)+slope*F(b-c,S)-j
            if budget<0:assert ln==0
            else:
                if recompute:
                    ar,ai,an=cache[b];br,bi,bn=cache[c]
                    assert (len(ar)+len(br))*(4*Q)**2<2**63
                    co=np.correlate(ar,br,'full')+np.correlate(ai,bi,'full')
                    raw=an+bn-2*max(0,int(co.max()))
                    assert ln==raw-10*(len(ar)+len(br))*Q-10*(QQ//2**30)
                margin=F(ln,QQ)-3*F(summary['pi_upper'])*budget
                assert margin>0
                minimum=margin if minimum is None else min(minimum,margin)
        else:raise AssertionError(method)
        methods[method]+=1
if previous is not None:check_root(previous,leaves)
assert expected==(last_i,80)
assert roots==sum(i-89 for i in range(first_i,last_i))
assert methods==summary['accepted'] and sum(methods)==summary['total']
assert minimum==F(summary['minmargin'])
print('PASS',dict(initial_roots=roots,closed_leaves=sum(methods),methods=methods,maximum_leaves_per_root=max_leaves,strict_minimum_margin=str(minimum),all_correlations_recomputed=recompute),flush=True)
