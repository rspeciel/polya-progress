import argparse, json, math, platform
from pathlib import Path
import numpy as np

pi=math.pi
parser=argparse.ArgumentParser(description='Floating stress diagnostics for arXiv:2610.27707v1 Theorem 2.1; no interval certification.')
parser.add_argument('--quadrature-order',type=int,default=128)
parser.add_argument('--output',type=Path,default=Path(__file__).with_suffix('.json'))
args=parser.parse_args()
GQX,GQW=np.polynomial.legendre.leggauss(args.quadrature_order)
def brentq(f,a,b,xtol=1e-11):
    fa,fb=f(a),f(b)
    if fa==0:return a
    if fb==0:return b
    if fa*fb>0:raise ValueError((a,b,fa,fb))
    for _ in range(70):
        c=(a+b)/2;fc=f(c)
        if abs(b-a)<xtol or c==a or c==b:return c
        if fa*fc>0:a,fa=c,fc
        else:b,fb=c,fc
    return (a+b)/2
rng=np.random.default_rng(261027707)

def g(L,z):
    if z>=L: return 0.0
    th=math.acos(max(0.,min(1.,z/L)))
    if th<.04:
        v=th**3*(1/3+th**2*(-1/30+th**2*(1/840-th**2/45360)))
    else: v=math.sin(th)-th*math.cos(th)
    return L*v/pi

def action(K,mu,z):
    if z>=mu: return g(K,z)
    u=math.sqrt((K-z)*(K+z));v=math.sqrt((mu-z)*(mu+z))
    diff=(K-mu)*(K+mu)/(u+v)
    phase=math.atan2(z*diff,z*z+u*v)
    return (diff-z*phase)/pi

def geom(mu,T):
    K=mu+pi*T
    qmax=max(0,math.ceil(T+.25)-1)
    nodes=np.array([brentq(lambda z: action(K,mu,z)-(j-.25),0,K,xtol=1e-11) for j in range(1,qmax+1)])
    return K,nodes

def tail_area(K,mu,a):
    if a>=K:return 0.
    cuts=[x for x in [mu] if a<x<K]
    ans=0.
    pts=[a]+cuts+[K]
    for lo,hi in zip(pts[:-1],pts[1:]):
        mid=(hi+lo)/2;half=(hi-lo)/2
        ans+=half*sum(w*action(K,mu,mid+half*t) for t,w in zip(GQX,GQW))
    return ans

def max_count(r):
    if not len(r):return 0,0.
    frac=r-np.floor(r)
    events=np.unique(np.r_[0.,.5,frac[(frac>0)&(frac<.5)],(1-frac)[((1-frac)>0)&((1-frac)<.5)]])
    alpha=np.r_[0.,.5,(events[:-1]+events[1:])/2]
    vals=np.ceil(r[None,:]-alpha[:,None])-np.floor(-r[None,:]-alpha[:,None])-1
    counts=vals.sum(axis=1)
    j=int(np.argmax(counts))
    return int(counts[j]),float(alpha[j])

cases=[]
for mu in [1e-7,.01,.5,.999,1,1.001,2,10,100,10000]:
    for T in [1+1e-7,1.25,1.75,1.9999999,2.0000001,3.75,5.99,10.25,30.75,100.01]:
        cases.append((mu,T))
for _ in range(220):
    cases.append((10**rng.uniform(-5,4),10**rng.uniform(0,2)+1e-8))
# Deliberately put the curvature interface c close to quadrature nodes and integers.
for mu in [1,2,10,100]:
    for target in [.75,1,1.75,2,2.75,5]:
        for delta in [-1e-7,0.,1e-7]:
            K=brentq(lambda k:g(k,mu)-(target+delta),mu+1e-8,mu+1000)
            T=(K-mu)/pi
            if T>1:cases.append((mu,T))

min_q=(float('inf'),None)
min_D=(float('inf'),None)
min_D_nonzero=(float('inf'),None)
fail=[];qchecks=0;tailchecks=0
for ci,(mu,T) in enumerate(cases):
    K,nodes=geom(mu,T)
    # Q_n via layer cake, avoiding numerical inversion inside quadrature.
    if mu>=1:
        for n in range(1,len(nodes)+1):
            xn=brentq(lambda z:action(K,mu,z)-n,0,K,xtol=1e-11) if n<T else 0.
            integ=tail_area(K,mu,xn)+n*xn
            Q=2*integ-2*sum(nodes[:n])-n
            qchecks+=1
            row={'mu':mu,'T':T,'K':K,'n':n,'Q':float(Q),'c':g(K,mu)}
            if Q<min_q[0]:min_q=(float(Q),row)
            if Q<-.0001:fail.append({'kind':'Q','data':row})
    aa=[0.,.25,.5,1.,mu,K*.1,K*.5,K*.9]
    aa+=list(K*rng.random(6))
    aa+=list(nodes[::max(1,len(nodes)//5)]*.999999)
    for a in aa:
        if a>=K:continue
        r=nodes[nodes>a]-a
        count,alpha=max_count(r)
        D=2*tail_area(K,mu,a)-count
        tailchecks+=1
        row={'mu':mu,'T':T,'K':K,'a':float(a),'alpha':alpha,'count':count,'D':float(D)}
        if D<min_D[0]:min_D=(float(D),row)
        if count and D<min_D_nonzero[0]:min_D_nonzero=(float(D),row)
        if D<-.0001:fail.append({'kind':'D','data':row})
    if (ci+1)%100==0:print('progress',ci+1,'of',len(cases),flush=True)
result={'classification':'floating diagnostic, not interval certification','seed':261027707,'quadrature_order':args.quadrature_order,'geometries':len(cases),'Q_checks':qchecks,'tail_checks':tailchecks,'min_Q':min_q[1],'min_D':min_D[1],'min_D_nonzero_count':min_D_nonzero[1],'failures':fail,'versions':{'python':platform.python_version(),'numpy':np.__version__}}
args.output.write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
