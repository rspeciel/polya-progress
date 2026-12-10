"""Exact rational interval certificate; no floating operations enter assertions.

Checks an above-threshold stable concentric angular doublet m=2,n=1.
J_m and K_m=(pi/2)Y_m-gamma J_m are bounded by convergent series.
Their determinant, derivatives and logarithms use rational arithmetic only.
"""
from fractions import Fraction as F
from math import factorial

class I:
    def __init__(self,a,b=None):
        if isinstance(a,I): self.lo,self.hi=a.lo,a.hi; return
        self.lo=F(a); self.hi=F(a if b is None else b)
        assert self.lo<=self.hi
    def __add__(self,o):
        o=I(o); return I(self.lo+o.lo,self.hi+o.hi)
    __radd__=__add__
    def __neg__(self): return I(-self.hi,-self.lo)
    def __sub__(self,o): return self+-I(o)
    def __rsub__(self,o): return I(o)+-self
    def __mul__(self,o):
        o=I(o); v=[self.lo*o.lo,self.lo*o.hi,self.hi*o.lo,self.hi*o.hi]
        return I(min(v),max(v))
    __rmul__=__mul__
    def inv(self):
        assert self.lo*self.hi>0
        return I(1/self.hi,1/self.lo)
    def __truediv__(self,o): return self*I(o).inv()
    def __rtruediv__(self,o): return I(o)*self.inv()
    def __pow__(self,n):
        assert isinstance(n,int)
        if n<0:return self.inv()**(-n)
        if n==0:return I(1)
        if self.lo>=0:return I(self.lo**n,self.hi**n)
        if self.hi<=0:return ((-self)**n)*(-1 if n%2 else 1)
        if n%2:return I(self.lo**n,self.hi**n)
        return I(0,max(abs(self.lo),abs(self.hi))**n)
    def display(self,digits=12):
        scale=10**digits
        lo=self.lo*scale; hi=self.hi*scale
        a=lo.numerator//lo.denominator
        b=-((-hi.numerator)//hi.denominator)
        def fmt(v):
            sign='-' if v<0 else '';v=abs(v)
            return sign+str(v//scale)+'.'+str(v%scale).zfill(digits)
        return '['+fmt(a)+', '+fmt(b)+']'

def log_point(z,N=80):
    assert z>0
    t=(z-1)/(z+1)
    s=2*sum((t**(2*n+1)/F(2*n+1) for n in range(N)),F(0))
    rem=2*abs(t)**(2*N+1)/(F(2*N+1)*(1-t*t))
    return I(s-rem,s+rem)

def log(z):
    z=I(z)
    return I(log_point(z.lo).lo,log_point(z.hi).hi)

def harmonic(n):return sum((F(1,j) for j in range(1,n+1)),F(0))

def JK(m,z,N=32):
    z=I(z); assert z.lo>0
    t=z/2
    J=sum(((-1)**j*t**(2*j+m)/F(factorial(j)*factorial(m+j)) for j in range(N)),I(0))
    rho=t.hi*t.hi/F((N+1)*(N+m+1))
    assert rho<1
    jt=t.hi**(2*N+m)/F(factorial(N)*factorial(N+m))/(1-rho)
    J=J+I(-jt,jt)
    P=sum((F(factorial(m-j-1),factorial(j))*t**(2*j-m) for j in range(m)),I(0))
    H=sum(((-1)**j*(harmonic(j)+harmonic(m+j))*t**(2*j+m)/F(factorial(j)*factorial(m+j)) for j in range(N)),I(0))
    # For j>=N, the successive harmonic-number ratio is <2.
    hrho=2*t.hi*t.hi/F((N+1)*(N+m+1));assert hrho<1
    ht=(harmonic(N)+harmonic(m+N))*t.hi**(2*N+m)/F(factorial(N)*factorial(m+N))/(1-hrho)
    H=H+I(-ht,ht)
    return J,log(t)*J-(P+H)/2

def characteristic(m,k,r,derivatives=False):
    k,r=I(k),I(r)
    jx,yx=JK(m,k*r);jy,yy=JK(m,k)
    val=jx*yy-yx*jy
    if not derivatives:return val
    jxm,yxm=JK(m-1,k*r);jym,yym=JK(m-1,k)
    jxp=jxm-m/(k*r)*jx; yxp=yxm-m/(k*r)*yx
    jyp=jym-m/k*jy; yyp=yym-m/k*yy
    dr=k*(jxp*yy-yxp*jy)
    dk=r*(jxp*yy-yxp*jy)+jx*yyp-yx*jyp
    return val,dr,dk

def stationary_derivative(k,r):
    k,r=I(k),I(r)
    _,dr,dk=characteristic(2,k,r,True)
    return (1-r*r)*(-2*k*dr/dk)-2*r*k*k

def dtn(m,k,r):
    val,dr,_=characteristic(m,k,r,True)
    return -dr/val

if __name__=='__main__':
    Rminus=F('0.15570');Rplus=F('0.15573')
    boxes=[(Rminus,I('5.1709220904','5.1709220907')),
           (Rplus,I('5.1709468464','5.1709468467'))]
    slopes=[]
    for r,k in boxes:
        low=characteristic(2,k.lo,r);high=characteristic(2,k.hi,r)
        print('r=',r,'k=',k.display())
        print('C(k lower)=',low.display(16),'C(k upper)=',high.display(16))
        assert low.lo>0 and high.hi<0
        slope=stationary_derivative(k,r);slopes.append(slope)
        print('normalized radius derivative=',slope.display())
    assert slopes[0].hi<0 and slopes[1].lo>0
    r=I(Rminus,Rplus)
    k=I(boxes[0][1].lo,boxes[1][1].hi)
    q=1-r*r;lam=k*k
    D1=dtn(1,k,r)
    kap=2-lam*r*r/(q*(r*D1+1))
    print('uniform D1=',D1.display())
    print('stationary K=',kap.display())
    assert kap.lo>1 and kap.hi<2
    frr=4*lam*(kap-1)/q
    fdd=2*lam*lam*r*r*kap/(q*(4-kap*kap))
    print('stationary Frr=',frr.display())
    print('stationary Fdd=',fdd.display())
    assert frr.lo>0 and fdd.lo>0
    print('stationary normalized eigenvalue=',(q*lam).display())
    assert (q*lam).lo>20
    # Rank: v=sqrt(rho)R gives radial potential (m^2-1/4)/rho^2.
    # At n=2 use pi>3, uniformly in m>=0. Angular monotonicity then
    # gives only (m,n)=(0,1) and (1,1) below the first m=2 branch.
    second_radial_lower=36/(1-r.lo)**2-1/(4*r.lo*r.lo)
    assert second_radial_lower>lam.hi
    print('uniform all-angular second radial lower bound >',I(second_radial_lower).display())
    print('ALL EXACT-RATIONAL ASSERTIONS PASSED')
