from fractions import Fraction as F
from math import isqrt
from functools import lru_cache
from collections import Counter

n = 5250001
t = F(5336,1469997999)
w = t/20
rho = F(280000000000,n*n)
pil = F(314159265358979323846,10**20)
piu = pil + F(1,10**20)

def atan_sum(q,N):
    return sum((F((-1)**j,(2*j+1)*q**(2*j+1))
                for j in range(N)), F(0))
assert pil < 16*atan_sum(5,20)-4*atan_sum(239,21)
assert piu > 16*atan_sum(5,21)-4*atan_sum(239,20)

def floor(x):
    return x.numerator//x.denominator

def ceil(x):
    return -floor(-x)

@lru_cache(None)
def disk(Q):
    q = floor(Q)
    return sum(isqrt(q-a*a) for a in range(1,isqrt(q)+1))

@lru_cache(None)
def count(E):
    return (disk(n*n*E/piu**2),
            disk(n*n*E/(pil**2*(1-E/4))))

def exact(E):
    ql = floor(n*n*E/piu**2)
    qu = floor(n*n*E/(pil**2*(1-E/4)))
    N = disk(F(ql))
    def term(k,pi,upper):
        z = pi*k/n
        return z*z-z**4/12+(z**6/360 if upper else 0)
    for a in range(1,isqrt(qu)+1):
        for b in range(1+isqrt(max(0,ql-a*a)),1+isqrt(qu-a*a)):
            lo = term(a,pil,False)+term(b,pil,False)
            hi = term(a,piu,True)+term(b,piu,True)
            assert hi < E or lo > E
            N += int(hi < E)
    return N

assert [exact(E) for E in (t-w,t,t+w)] == [7560576,7958533,8356578]
m = n-1
budget_numerator = t*(m*m+7*m-F(7,2)*5000000000)
assert floor(budget_numerator/(4*piu)) == 7956692
assert floor(budget_numerator/(4*pil)) == 7956692
N0 = 7958533
rstar = rho/(1-rho)
assert count(t-rstar*w) == (7954486,7954490)
assert count(t-F(4,1000)*w) == (7956989,7956991)
assert count(t+F(6,1000)*w) == (7960959,7960967)
assert (rho-F(1,251))*(rho+F(3,497)) < (F(99,100)*rho)**2

assert count(t-F(3,400)*w) == (7955570,7955586)

def weight_sum(bins,sign):
    total = F(0)
    for x,y in zip(bins,bins[1:]):
        if sign < 0:
            lo,hi = t-y*w,t-x*w
            a = rho-y/(1+y)
        else:
            lo,hi = t+x*w,t+y*w
            a = rho+x/(1-x)
        assert a > 0
        nbin = ((N0 if hi==t else count(hi)[1])
                -(N0 if lo==t else count(lo)[0]))
        total += F(nbin)/(a*a)
    return total

neg = [F(i,10000) for i in range(76)]
pos = ([F(i,1000) for i in range(21)]
       +[F(i,200) for i in range(5,21)]
       +[F(i,100) for i in range(11,101)])
assert weight_sum(neg,-1) < 130000000
assert weight_sum(pos,1) < 41000000

c = F(31415926,10**7)**2/n**2*F(999999,1000000)
cu = F(31415927,10**7)**2/n**2

def sqrtfloor(z):
    assert z >= 0
    return isqrt(floor(z))

def scalar_certificate(mu,alpha):
    hist = Counter()
    for b in range(1,3101):
        k0 = sqrtfloor((t/c-b*b)*10**12)
        kl = F(k0,10**6)
        ku = kl+F(1,10**6)
        K = floor(kl)
        assert K == floor(ku)
        z = (t-w)/c-b*b
        A = sqrtfloor(z)
        if A*A < z:
            A += 1
        L = K-A
        Ku = sqrtfloor(t/cu-b*b)
        assert A >= 143 and L >= 79 and A <= Ku <= K
        e = K-Ku
        thl,thu = kl-K,ku-K
        vl,vu = 2*c*kl/w,2*c*ku/w
        first = F(L+1,L)*(mu/vu-thu)
        cross = max(2*mu/v*(F(1,2)-th)
                    for v in (vl,vu) for th in (thl,thu))
        square = max((F(1,2)-th)**2 for th in (thl,thu))
        gl = first-(alpha*mu/vl**2+cross+square)/(2*L)
        hist[max(0,ceil(gl)-e)] += 1
    return hist

assert scalar_certificate(F(99,10000),F(4,5)) == {
    0:1178,1:1792,2:122,3:8}
assert scalar_certificate(F(8,1000),F(2,100)) == {
    0:705,1:2132,2:236,3:27}

beta = F(160000,n)*F(99,100)**2
assert 28*piu*3300/n < F(7,125)
assert beta*(F(1750000,n)-F(7,125)) > F(8,1000)
assert beta*(F(7,10)-F(7,125)) < F(2,100)
print("All rational certificates passed.")
