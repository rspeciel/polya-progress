#!/usr/bin/env python3
"""Exact arithmetic counterexample to the period-eight signed Fourier loss conjecture.
Run with Python 3 (without -O): python3 period8_certificate.py
Only the Python standard library is required.
"""
from fractions import Fraction as Q
from math import factorial
from itertools import product
from collections import Counter
from functools import lru_cache

N = 512
S = 10**12
D = 10**9
KL, KU = 616850275, 616850276
C = D * 10000 // 30001

# Geometry: pixel centers (i/48,j/48) on the unit torus.
width = (24,24,24,24,17,15,13,12,10,9,8,7,7,6,5,5,4,4,3,3,3,3,3,3,3)
def delta(i):
    return min(i,48-i)
K = [(i,j) for i,j in product(range(48),repeat=2)
     if delta(j) <= width[delta(i)] or
     (min(delta(i),delta(j)) >= 21 and (delta(i),delta(j)) != (21,21))]
assert len(K) == 988
assert set(K) == {(j,i) for i,j in K}
assert set(K) == {((-i)%48,j) for i,j in K}
assert set(K) == {(i,(-j)%48) for i,j in K}
area = 1-Q(len(K),48**2)
assert area == Q(329,576)

# Fourier coefficients: |T_hat(r,s)-T[r,s]/S| < 1/S.
T = {(0,0):428819444444,(1,0):169026148163,(1,1):20696966755,
     (2,0):92214271778,(2,1):-65933303655,(2,2):-11355261008,
     (3,0):20460371595,(3,1):-25023996060,(3,2):-2926834705}
assert set(T) == {(r,s) for r in range(4) for s in range(r+1) if r*r+s*s <= 14}
assert all(abs(v)<S for v in T.values())

# Machin's identity and alternating sums enclose pi.
def atan(q):
    v = sum((Q((-1)**k,(2*k+1)*q**(2*k+1)) for k in range(30)),Q(0))
    return v,v+Q(1,61*q**61)
p = Q(314159265358979323846,10**20)
P = p+Q(1,10**20)
a,b = atan(5)
d,e = atan(239)
assert p < 16*a-4*e <= 16*b-4*d < P
assert Q(KL,10**9) < p*p/16
assert P*P/16 < Q(KU,10**9)
assert P < Q(22,7)
assert Q(4,1)/p*(2+1) < Q(387,100)  # < sqrt(15)
assert Q(387,100)**2 < 15

# Alternating Taylor enclosure, with rational interval endpoints.
def trig(r,sinc=False):
    l,u = p*r,P*r
    lo=hi=Q(0)
    for k in range(15):
        f=factorial(2*k+int(sinc))
        if k%2:
            lo-=u**(2*k)/f
            hi-=l**(2*k)/f
        else:
            lo+=l**(2*k)/f
            hi+=u**(2*k)/f
    return lo-u**30/factorial(30+int(sinc)),hi

def cosgrid(q):
    j=q%48
    j=min(j,48-j)
    if j<=12:
        return trig(Q(j,24))
    l,u=trig(Q(24-j,24))
    return -u,-l

def mul(I,J):
    a=[x*y for x in I for y in J]
    return min(a),max(a)
R=10**24
def outward(I):
    l,u=I
    return int(l*R//1),int(-((-u*R)//1))
cosines=[outward(cosgrid(j)) for j in range(48)]
sincs=[outward(trig(Q(j,48),True)) for j in range(4)]
for (r,s),t0 in T.items():
    lo=hi=0
    counts=Counter(((r*i)%48,(s*j)%48) for i,j in K)
    for (i,j),v in counts.items():
        l,u=mul(cosines[i],cosines[j])
        lo+=v*l
        hi+=v*u
    lo,hi=mul(mul((lo,hi),sincs[r]),sincs[s])
    den=48**2*R**4
    assert (t0-1)*den < S*lo <= S*hi < (t0+1)*den

def t(r,s):
    return T.get((max(abs(r),abs(s)),min(abs(r),abs(s))),0)

# Energy intervals on the twist quadrant, in units of 1/Qden.
labels=list(product(range(-3,3),repeat=2))
L=[[min((2*N*n+i)**2,(2*N*n+i+1)**2) for n in range(-3,3)] for i in range(N)]
U=[[max((2*N*n+i)**2,(2*N*n+i+1)**2) for n in range(-3,3)] for i in range(N)]
Qden=10**9*(2*N)**2
E=Q(9999,10000)
e0=9999*(Qden//10000)
assert e0==E*Qden
assert Q(KL,10**9)*9 > 4
assert Q(KL,10**9)*Q(7,2)**2 > 4

@lru_cache(maxsize=100000)
def coeff(v):
    u=KU*v
    if u>=4*Qden:
        return 0
    g=u-e0
    return D*(30001*Qden-10000*g)//(30001*g)

@lru_cache(None)
def templates(inds):
    p=[labels[i] for i in inds]
    f=len(p)
    pairs=[(i,j) for i in range(f) for j in range(i,f)]
    A=[C*S*t(p[i][0]-p[j][0],p[i][1]-p[j][1]) for i,j in pairs]
    B=[]
    for r,s in labels:
        v=[t(r-u,s-v) for u,v in p]
        B.append([v[i]*v[j] for i,j in pairs])
    return pairs,A,B

# Fraction-free symmetric elimination; if a pivot vanishes,
# the already certified positive directions still give a lower bound.
def positive(G):
    f=len(G)
    prev=1
    pos=0
    for k in range(f):
        p=G[k][k]
        if p==0:
            return pos
        pos+=int(p*prev>0)
        for i in range(k+1,f):
            for j in range(i,f):
                num=p*G[i][j]-G[k][i]*G[k][j]
                G[i][j],rem=divmod(num,prev)
                assert rem==0
        prev=p
    return pos

def box(i,j):
    inds=[]
    pot=0
    cross=False
    upper=[]
    for k,(r,s) in enumerate(product(range(6),repeat=2)):
        l=KL*(L[i][r]+L[j][s])
        v=U[i][r]+U[j][s]
        u=KU*v
        upper.append(v)
        if l<=e0:
            pot+=1
            if u>=e0:
                cross=True
            else:
                inds.append(k)
    if cross:
        return min(7,pot),True
    f=len(inds)
    assert f<=7
    if f==0:
        return 0,False
    pairs,A,B=templates(tuple(inds))
    ds=[coeff(v) for v in upper]
    z=A.copy()
    for d,b in zip(ds,B):
        if d:
            for k,v in enumerate(b):
                z[k]+=d*v
    err=f*S*(C+2*sum(map(abs,ds)))
    G=[[0]*f for _ in range(f)]
    for (r,s),v in zip(pairs,z):
        G[r][s]=v-(err if r==s else 0)
    return f-positive(G),False

def main():
    hist=[0]*8
    cross=0
    for i in range(N):
        for j in range(i,N):
            q,crossed=box(i,j)
            w=1 if i==j else 2
            hist[q]+=w
            cross+=w*crossed
    assert sum(hist)==N*N
    loss=sum(k*v for k,v in enumerate(hist))
    print('Histogram:',hist,flush=True)
    print('Pole boxes:',cross,flush=True)
    print('Weighted sum:',loss,flush=True)
    print('Certified upper bound:',Q(loss,N*N),flush=True)
    assert hist==[0,83895,71252,94443,9954,672,1622,306]
    assert cross==2600
    assert loss==564778
    target=Q(56,11)*(E-Q(10032,10000)*area)
    assert target==Q(32599,15000)
    assert Q(loss,N*N)<target
    print('All exact checks passed; strict violation even for 1.0032.')

if __name__=='__main__':
    main()
