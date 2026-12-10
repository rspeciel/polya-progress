from fractions import Fraction as F
from math import factorial
pi0=F('3.141592653589793'); pi1=F('3.141592653589794')
E=F(9999,10000); c=F(51,50)
# T'=1+T^2 coefficient recurrence for polynomial lower bound on tan.
cs=[F(1),F(1,3),F(2,15),F(17,315),F(62,2835),F(1382,155925)]
def T(t): return sum(v*t**(2*i+1) for i,v in enumerate(cs))
# z in [pi/2, sqrt(8)] is covered by these grid intervals.
assert F(15707,10000)<pi0/2 and F(28285,10000)**2>8
margin=min((l:=F(i,10000))*(l+T(pi0-F(i+1,10000)))-8/c for i in range(15707,28285))
assert margin>0
print('tan margin',float(margin))
# interval primitives, all intervals rational
I=lambda x:(F(x),F(x))
pi=(pi0,pi1)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def sub(a,b):return add(a,neg(b))
def mul(a,b):
 v=[x*y for x in a for y in b]; return min(v),max(v)
def div(a,b):
 assert b[0]*b[1]>0
 return mul(a,(1/b[1],1/b[0]))
def sq(a):
 assert a[0]>=0
 return a[0]**2,a[1]**2
# polynomial with a uniform remainder enclosure; coefficients of signed series
def ser(u,kind):
 def coeff(j):
  if kind=='J0': return F((-1)**j,4**j*factorial(j)**2)
  if kind=='J1': return F((-1)**j,2*4**j*factorial(j)*factorial(j+1))
  if kind=='cos': return F((-1)**j,factorial(2*j))
  if kind=='sin': return F((-1)**j,factorial(2*j+1))
 assert 0<=u[0]<=u[1]<8
 v=I(0)
 for j in range(15,-1,-1):v=add(I(coeff(j)),mul(u,v))
 rem=abs(coeff(16))*u[1]**16
 return add(v,(-rem,rem))
def gcheck(s,g):
 # physical eigenvalue lower bound on square side 8
 if s*pi1<=1:
  u=div(I(64*g*s),pi)
  assert u[1]<8
  return ser(u,'J0')[0]
 assert s*pi0>1
 tau2=div(I(64*g),sq(pi))
 d=sub(I(s),div(I(1),pi))
 z2=mul(I(16*g),sq(d)); tz=div(mul(I(32*g),d),pi)
 assert tau2[1]<8 and z2[1]<1
 return sub(mul(ser(tau2,'J0'),ser(z2,'cos')),mul(tz,mul(ser(tau2,'J1'),ser(z2,'sin'))))[0]
assert gcheck(F('.28'),E)>0
# endpoint area, lower bounds g(a), g(a/2), radius p, diagonal radius q
rows='''
.350 .8073 1.6221 .580 0
.420 .6485 1.3517 .310 .236
.460 .5732 1.2342 .200 .163
.475 .5476 1.1952 .166 .136
.485 .53127 1.17064 .1464 .1180
.489 .52490 1.16106 .1380 .1107
.490 .52332 1.15869 .1359 .1089
.491 .52174 1.15633 .1338 .1071
.492 .52017 1.15398 .1317 .1053
'''
prev=F('.28')
for line in rows.strip().splitlines():
 a,L,M,p,q=map(F,line.split())
 assert gcheck(a,L)>0 and gcheck(a/2,M)>0
 assert L<E<M
 h2=(pi1*p/4)**2
 assert M-E-h2>0 and (M-E-h2)**2>4*h2*(E-L)
 if q:
  # q <= 1 - (8 sqrt(2) a sqrt(cE))/(2pi)
  assert (1-q)**2*pi0**2>32*a*a*c*E
 if p>F(1,2):
  assert p*p<=F(1,2)
  upper=2-2*p*p
 else:
  upper=2-pi0*p*p+8*max(F(0),F(1,2)-p-q)**2
 lower=16*E*prev/pi1
 assert upper<lower,(a,float(upper),float(lower))
 print('row',float(a),float(upper),float(lower),'g margins',float(gcheck(a,L)),float(gcheck(a/2,M)))
 prev=a
