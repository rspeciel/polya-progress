from fractions import Fraction as Q
from math import factorial
D=10**24
class I:
 def __init__(self,a,b=None):
  if isinstance(a,I): self.l,self.u=a.l,a.u; return
  a=Q(a); b=a if b is None else Q(b); self.l=(a*D).__floor__(); self.u=(b*D).__ceil__()
 @classmethod
 def raw(cls,l,u):
  x=object.__new__(cls); x.l=l; x.u=u; return x
 def __add__(a,b):
  b=I(b); return I.raw(a.l+b.l,a.u+b.u)
 __radd__=__add__
 def __neg__(a): return I.raw(-a.u,-a.l)
 def __sub__(a,b):return a+-I(b)
 def __rsub__(a,b):return I(b)+-a
 def __mul__(a,b):
  b=I(b); t=[x*y for x in [a.l,a.u] for y in [b.l,b.u]]; return I.raw(min(t)//D,-((-max(t))//D))
 __rmul__=__mul__
 def __truediv__(a,b):
  b=I(b); assert b.l*b.u>0; return a*I.raw(D*D//b.u,-((-D*D)//b.l))
 def __rtruediv__(a,b):return I(b)/a
 def __pow__(a,n):
  z=I(1)
  for _ in range(n):z=z*a
  return z
err=I('-1e-22','1e-22')
v=Q(9,799);g=Q(7200,718301);e=g+Q(1,10**7);h=(e+v)/(1-e/6)-v;nu=v/h;k2=1+nu;c=nu/k2
H=[Q(0)]
for j in range(1,25):H.append(H[-1]+Q(1,j))
def bs(r,a):
 x=a*r*r/4
 A=I(0);Ap=I(0);S=I(0);Sp=I(0)
 for j in range(25):
  t=Q((-1)**j,factorial(j)**2)*x**j
  A+=t;S-=H[j]*t
  if j: Ap+=2*j*t/r;Sp-=2*j*H[j]*t/r
 return A+err,Ap+err,S+err,Sp+err

def log(x):
 y=(x-1)/(x+1)
 return 2*sum((y**(2*j+1)/(2*j+1) for j in range(40)),I(0))+err

def d(r):
 a,ap,*_=bs(r,Q(1));return -ap/a

def uv(rho,r):
 a,ap,s,sp=bs(rho,k2); dp=a/rho+sp; b=d(rho)
 al=rho*(dp/k2+b*s);be=-rho*(b*a+ap/k2)
 a,ap,s,sp=bs(r,k2);l=log(r/rho);D0=a*l+s;D1=ap*l+a/r+sp
 return c+al*a+be*D0, al*ap+be*D1

def sub(a,b,n=100):
 a,b=Q(a),Q(b)
 return [I(a+(b-a)*i/n,a+(b-a)*(i+1)/n) for i in range(n)]
def hull(xs):return I.raw(min(x.l for x in xs),max(x.u for x in xs))

def below(a,b): return Q(a.u,D)<Q(b)
def above(a,b): return Q(a.l,D)>Q(b)
assert below(uv(I('1.448'),I('2.899'))[1],'-0.000905')
assert above(uv(I('1.448'),I('2.900'))[1],'0.000213')
assert above(hull([uv(I('1.448'),r)[0]
                   for r in sub('2.899','2.900')]),'0.000128')
assert below(uv(I('1.449'),I('2.900'))[0],'-0.000349')
assert below(hull([uv(r,I('2.897'))[1]
                   for r in sub('1.448','1.449')]),'-0.00307')
assert above(hull([uv(r,I('2.903'))[1]
                   for r in sub('1.448','1.449')]),'0.00298')
assert below(d(I('1.449')),'1.018866')
assert (Q('1.448')**2+nu*Q('2.897')**2
        -2*Q('1.449')*Q('1.018866'))/k2>Q('4.02957')
assert h<Q('0.010059377')
assert Q('4.02957')*Q('3.14159')/Q('0.010059377')>Q('1258.4')

# Additional rational checks from the intake, separate from the supplied assertions.
# The derivative of a harmonic term includes both the harmonic coefficient
# and the derivative factor. The ratio 1/50 dominates the subsequent tails.
bessel_tail = Q('4.5')**25 / factorial(25)**2 * 25 * 50 / Q('1.44') * Q(50,49)
log_tail = 2 * Q('0.34')**81 / (81 * (1-Q('0.34')**2))
assert bessel_tail < Q('1e-22') and log_tail < Q('1e-22')
assert Q('2.903') / Q('1.448') < Q('2.01')
assert k2 * Q('2.903')**2 / 4 < Q('4.5')
pi_upper = Q(22,7)
alpha_cost = Q(10027,10000)
assert 2*(pi_upper/(2*(23000-1)))**2 < Q('1e-7')
assert alpha_cost * Q(1257,2) + 625 > 4*pi_upper/g
assert alpha_cost * Q(1257,4) + 950 > 4*pi_upper/g
assert 1300 > 4*pi_upper/g
assert Q(5,9)*Q(27,4)/(Q(81,80)-4*nu/45)*pi_upper < 13
print("Passed all 10 supplied interval assertions and the supplemental scalar checks.")
