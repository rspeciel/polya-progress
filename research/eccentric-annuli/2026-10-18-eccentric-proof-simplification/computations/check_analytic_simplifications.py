"""Optional exact checks for the displayed, hand-checkable proof arithmetic.

No sampled parameter grid, Bessel evaluation, or accepted certificate is used.
The manuscript gives the coefficient formulas and positivity identities.
"""
from fractions import Fraction as F
from math import comb, factorial
import json

class I:
    def __init__(self, lo, hi=None):
        self.lo, self.hi = F(lo), F(lo if hi is None else hi)
        assert self.lo <= self.hi
    def __add__(self, other):
        other = other if isinstance(other, I) else I(other)
        return I(self.lo+other.lo, self.hi+other.hi)
    __radd__ = __add__
    def __neg__(self):
        return I(-self.hi, -self.lo)
    def __sub__(self, other):
        return self + (-other if isinstance(other, I) else -I(other))
    def __rsub__(self, other):
        return I(other) + -self
    def __mul__(self, other):
        other = other if isinstance(other, I) else I(other)
        v=[a*b for a in (self.lo,self.hi) for b in (other.lo,other.hi)]
        return I(min(v),max(v))
    __rmul__ = __mul__
    def __truediv__(self, other):
        other = other if isinstance(other, I) else I(other)
        assert not other.lo <= 0 <= other.hi
        return self * I(1/other.hi,1/other.lo)
    def __pow__(self, n):
        assert isinstance(n,int) and n>=0
        if n==0: return I(1)
        if self.lo>=0: return I(self.lo**n,self.hi**n)
        if self.hi<=0:
            return I(self.lo**n,self.hi**n) if n%2 else I(self.hi**n,self.lo**n)
        return I(self.lo**n,self.hi**n) if n%2 else I(0,max(-self.lo,self.hi)**n)

def atan_bounds(x):
    x=F(x)
    assert 0<=x<1
    s=sum(F((-1)**n,2*n+1)*x**(2*n+1) for n in range(14))
    return I(s,s+x**29/29)

pi=16*atan_bounds(F(1,5))-4*atan_bounds(F(1,239))
sqrt39=I(F(624499799839,10**11),F(624499799840,10**11))
assert sqrt39.lo**2<39<sqrt39.hi**2
arc=pi/2-I(atan_bounds(sqrt39.lo/19).lo,atan_bounds(sqrt39.hi/19).hi)
a=F(19,20)
mom=[I(a), (a*sqrt39/20+arc)/2]
for n in range(2,9):
    mom.append((a*(sqrt39/20)**n+n*mom[n-2])/(n+1))
coef=[]
for i in range(9):
    s=I(0)
    for j in (2,4,6,8):
        if j<i: continue
        inner=sum((comb(j-i,v)*7**v*(-2*pi)**(j-i-v)*mom[v+i]
                   for v in range(j-i+1)),I(0))
        s=s+F(4*2**i*(-1)**(j//2+1)*comb(j,i),factorial(j))*inner
    coef.append(s)
bounds=[(F(19,10),None),(F(0),F(1,5)),(F(18,5),None),
        (-F(9,20),-F(11,25)),(-F(23,20),F(0)),(F(0),F(3,20)),
        (F(13,100),None),(-F(3,200),-F(7,500)),(-F(11,1000),F(0))]
for n,(iv,(lo,hi)) in enumerate(zip(coef,bounds)):
    assert iv.lo>lo,(n,'lower')
    assert hi is None or iv.hi<hi,(n,'upper')

b=[F(18,5),F(11,25),-F(23,20),-F(3,20),F(13,100),F(7,500),-F(11,1000)]
bern=[sum(b[i]*2**i*F(comb(j,i),comb(6,i)) for i in range(j+1)) for j in range(7)]
assert bern==[F(18,5),F(281,75),F(269,75),F(153,50),F(842,375),F(538,375),F(63,125)]
assert min(bern)>F(1,2)
h=F(3,2)
assert F(18,5)-F(9,20)*h-F(23,20)*h*h-F(3,200)*h**5-F(11,1000)*h**6==F(6291,64000)
assert F(1557,676)<F(25,8)**2/4
assert F(26408,4725)<F(25,4)
assert F(71,40)**2>F(22,7) and F(29,40)**2>F(1,2)
assert F(221,500)**2>F(39,200)
assert F(123,1000)**2>F(3,200)

def E(a,t,s):
    assert s*s<1-a*a
    return 5*a/(6*s)-(a+a**3/6)/3+(3+2*a*a)/(6*t*s**3)
assert E(F(97,100),195,F(243,1000))<F(13,4)
assert E(F(19,20),150,F(39,125))<F(5,2)
u=F(97,100); s=F(243,1000)
assert 2*u*u*(3-2*u*u)/((1-u*u)*s)<147
assert F(125,3*195)*u**3/s+F(125*147,6*195**2)<1

rows=[(0,1,5),(1,1,13),(2,1,24),(0,2,30),(3,1,39),
      (1,2,45),(4,1,56),(2,2,64),(0,3,74),(5,1,75),
      (3,2,81),(6,1,96),(1,3,97)]
def modal_bound_exceeds(m,n,target):
    q=F(157,50)
    if m==0: return q*q*(F(n)-F(1,4))**2>target
    base=F(13 if m==1 else m*m+10*m)
    v=(n-1)*q
    gap=F(target)-base-v*v
    return gap<=0 or (v>0 and 4*v*v*base>gap*gap)
assert all(modal_bound_exceeds(m,n,t) for m,n,t in rows)
assert all(modal_bound_exceeds(m,n,100) for m,n in
           [(0,4),(1,4),(2,3),(3,3),(4,2),(5,2),(6,2),(7,1)])
ordered=[]
for m,n,t in rows: ordered.extend([t]*(1 if m==0 else 2))
assert len(ordered)==23 and ordered==sorted(ordered)
assert all(t>=4*j+1 for j,t in enumerate(ordered,1))
assert F(176,105)**2<3
print(json.dumps({'status':'passed','coefficient_bounds':9,
                  'bernstein_coefficients':7,'disk_comparison_entries':23,
                  'uses_special_functions':False,'uses_parameter_grid':False},indent=2))
