import numpy as np
from numba import njit
from fractions import Fraction as Q
S=1024
T=2**20
g=512
step=64

def lattice_norm(i,j):
    return 49*i*i+(8*j-4*i)**2
M=[(i,j) for i in range(-20,21) for j in range(-20,21)
   if lattice_norm(i,j)<=10000]
M0=[(i,j) for i,j in M if lattice_norm(i,j)<1600]
modes=np.array(M0,dtype=np.int64)
assert len(M)==563 and len(M0)==85

@njit
def bounds(i,j,g,r,s):
    a=2*g*i+2*r-g
    c=2*g*j+2*s-g
    x=7*a
    y=8*c-4*a
    lo=max(x,-x-14,0)**2+max(y-8,-y-16,0)**2
    hi=max(abs(x),abs(x+14))**2+max(abs(y-8),abs(y+16))**2
    den=196*g*g*10000
    return (lo*98696*S//den,(hi*98697*S+den-1)//den)

far=Q(0)
mass=Q(0)
for i,j in M:
    lo,hi=bounds.py_func(i,j,1,0,0)
    l,h=Q(lo,S),Q(hi,S)
    assert h<2500
    mass+=(1-h/5000)**2
    if lattice_norm(i,j)>=1600:
        assert l>120
        far+=(1-l/5000+l*l/75000000)**2/(l-120)
tail=(700-mass)/1580
assert far+tail<Q(91,100)
print('tail bounds',float(far),float(tail),flush=True)

@njit
def upper_R(lo,hi,E):
    value=T
    for k in range(len(lo)):
        if lo[k]>E:
            d=lo[k]-E
            value+=(T*S+d-1)//d
        elif hi[k]<E:
            d=2500*S*(E-lo[k])
            value-=(T*S*(2500*S-hi[k]))//d
        else:
            return T
    return value

@njit
def coverage(g,step):
    nb=120*S//step
    diff=np.zeros(nb+2,dtype=np.int64)
    for r in range(g//2):
        for s in range(g):
            lo=np.empty(len(modes),dtype=np.int64)
            hi=np.empty(len(modes),dtype=np.int64)
            for k in range(len(modes)):
                lo[k],hi[k]=bounds(modes[k,0],modes[k,1],g,r,s)
            order=np.argsort(lo)
            end=hi[order[0]]
            for k in range(1,len(order)+1):
                start=lo[order[k]] if k<len(order) else 120*S+1
                if start>end:
                    first=end//step+2
                    last=min((start-1)//step,nb)
                    if first<=last and upper_R(lo,hi,first*step)<0:
                        a,b=first,last+1
                        while b-a>1:
                            mid=(a+b)//2
                            if upper_R(lo,hi,mid*step)<0:
                                a=mid
                            else:
                                b=mid
                        diff[first]+=2
                        diff[a+1]-=2
                if k<len(order):
                    end=max(end,hi[order[k]])
                if end>=120*S:
                    break
    return np.cumsum(diff)[:nb+1]

counts=coverage(g,step)
margin=[int(counts[j])*40000*16*12-343*j*g*g for j in range(7,1921)]
assert min(margin)==34284224512
assert min(margin)>0
print('Minimum integer margin:',min(margin))
print('Certified phase squares at E=120:',counts[1920])
lo0,hi0=[],[]
den=49*10000
for i,j in M0:
    k=lattice_norm(i,j)
    lo0.append(k*98696*S//den)
    hi0.append((k*98697*S+den-1)//den)
assert upper_R(np.array(lo0,dtype=np.int64),np.array(hi0,dtype=np.int64),384)==-531484
print('Zero phase bound:',upper_R(np.array(lo0,dtype=np.int64),np.array(hi0,dtype=np.int64),384))
for E in (1,5,10,20,40,60,80,97,110,120):
    print(E,counts[E*16],counts[E*16]/g**2)
