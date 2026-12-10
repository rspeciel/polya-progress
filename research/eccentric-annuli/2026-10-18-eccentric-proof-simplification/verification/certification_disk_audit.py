"""Exact gapless audits of every disk envelope and the prefix-width proof."""
import csv,gzip,hashlib,math
from pathlib import Path
from fractions import Fraction as F

BASE=Path(__file__).resolve().parent;S=2**20
specs=[
 ('certification_disk_envelope_3_500_none_4-25_1.csv.gz',3,500,None,F(4,25),F(1),3977,'ecb4ad5a49d248a3fda45c0d035eb5c04e6e3ba9519a24cb5d7b6017f7f42e3e'),
 ('certification_disk_envelope_330_500_none_1-25_4.csv.gz',330,500,None,F(1,25),F(4),2592,'db0fa06601c90d28de47e1e7db5e9082887a575967fc23cc12a1e5441c7fb1d7'),
 ('certification_disk_envelope_500_1000_3-50_1-25_4.csv.gz',500,1000,F(3,50),F(1,25),F(4),8584,'c727472e1cd9ce5fb8ba8c588523e61f89d167650ff17da1b3b41bffc807d308'),
 ('certification_disk_band_1000_5000_eps_1_20.csv.gz',1000,5000,F(1,20),F(1,20),F(0),64274,'f5785f6de864465e43967d0515a1eff8e4226fac8f95b49d8371c9f388b950da'),
 ('certification_disk_envelope_5000_65536_4-25_4-25_1.csv.gz',5000,65536,F(4,25),F(4,25),F(1),242144,'b7c04e112f2f13bb9ac611a28bf48397184b9b9545a6d7a68feabf64ce590317'),
]
for filename,start,stop,U,V,C,count_expected,sha in specs:
    path=BASE/filename
    assert hashlib.sha256(path.read_bytes()).hexdigest()==sha
    coeff=[x for x in [U,V,C] if x is not None]
    Q=math.lcm(2,*(x.denominator for x in coeff));den=4*Q*S*S
    UL=None if U is None else int(Q*(F(1,2)-U))
    LL=None if V is None else int(Q*(F(1,2)+V));LC=int(Q*C)
    assert U is None or start>=2*(F(1,2)-U)
    assert V is None or start>=2*(F(1,2)+V)
    last=start*S;count=0;least=None
    with gzip.open(path,'rt') as f:
        for z in csv.DictReader(f):
            a,b,dl,du=map(int,z.values());assert a==last and a<b
            if LL is not None:
                sl=den*dl-(Q*b*b-4*LL*b*S-4*LC*S*S)
                assert sl>=0
                least=sl if least is None else min(least,sl)
            if UL is not None:
                su=Q*a*a-4*UL*a*S-den*du
                assert su>=0
                least=su if least is None else min(least,su)
            last=b;count+=1
    assert last==stop*S and count==count_expected
    print('PASS disk envelope',filename,'cells',count,'minimum_integer_slack',least,flush=True)

path=BASE/'root_disk_width_nodes.csv.gz'
assert hashlib.sha256(path.read_bytes()).hexdigest()=='44a001c8355163a11ee2c473af296cc56b8569150e07341b42a700d616c48f27'
nodes=[];s=128;den=4*s*s;prefix=[0]
with gzip.open(path,'rt') as f:
    for z in csv.DictReader(f):
        n,dl,du=map(int,z.values());assert n==len(nodes) and 0<=dl<=du
        nodes.append((dl,du))
        if n:prefix.append(max(prefix[-1],n*n-den*nodes[n-1][0]))
assert len(nodes)==64001
lower=min(n*n-den*nodes[n+1][1] for n in range(20*s,200*s))
upper=prefix[10*s]
assert F(lower,den)==F(121265,16384)
assert F(upper,den)==F(112097,16384)
assert F(lower-upper,den)==F(573,1024)>0
print('PASS residual mu>10 for every20<=k<=200; gap',F(lower-upper,den),flush=True)

piup=F(3141592653589794,10**15);least=None
for n in range(200*s,500*s):
    b=F(n+1,s);mu=(1-F(3,4)/piup)*b+F(25,9)/piup
    q=mu*s;ind=-(-q.numerator//q.denominator)
    gap=n*n-den*nodes[n+1][1]-prefix[ind]
    assert gap>0
    least=gap if least is None else min(least,gap)
assert least==157831
print('PASS all38400closed middle-frequency cells; strict prefix gap',F(least,den),flush=True)
