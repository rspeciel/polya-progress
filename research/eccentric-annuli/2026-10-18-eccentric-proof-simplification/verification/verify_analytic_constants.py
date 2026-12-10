"""Exact rational checks appearing in the analytic appendices.
Run with Python 3; no third-party packages are required.
"""

# sharp_nonzero_correlation_proof.md
from fractions import Fraction as F
rlo=F(2236067977,10**9); rhi=F(2236067978,10**9)
assert rlo*rlo < 5 < rhi*rhi
a=F(47,50)
T=[F(1),a]
for m in range(2,50):
    T.append(2*a*T[-1]-T[-2])
cc=[(F(8,5),F(-2,5)), (F(-16,25),F(-2,25)),
    (F(-12,25),F(7,25)), (F(-8,25),F(3,25)),
    (F(-4,25),F(2,25))]
for n in (2,4,6):
    ab=[2*a*cc[0][j]+sum(cc[h][j]*(
        T[2*h*n+1]/(2*h*n+1)-T[2*h*n-1]/(2*h*n-1))
        for h in range(1,5)) for j in range(2)]
    lo=ab[0]+ab[1]*(rlo if ab[1]>=0 else rhi)
    hi=ab[0]+ab[1]*(rhi if ab[1]>=0 else rlo)
    assert lo > F(6,5)
    print(n, lo.numerator*10**6//lo.denominator,
          (hi.numerator*10**6+hi.denominator-1)//hi.denominator)

print('PASS: sharp_nonzero_correlation_proof.md', flush=True)

# sharp_centered_low_frequency_proof.md
from fractions import Fraction as F
from math import comb, factorial

def E_upper(a,t,s,N):
    assert s*s < 1-a*a
    ar = sum(F(comb(2*n,n),4**n*(2*n+1))*a**(2*n+1)
             for n in range(N+1))
    return 5*a/(6*s)-ar/3+(3+2*a*a)/(6*t*s**3)

assert E_upper(F(47,50),46,F(341,1000),1)<F(5,2)
assert E_upper(F(47,50),92,F(341,1000),1)<F(9,4)
assert E_upper(F(91,100),44,F(414,1000),1)<2
assert E_upper(F(19,20),F(75,2),F(312,1000),2)<3
assert E_upper(F(49,50),75,F(497,2500),2)<F(51,10)
for a,s,H in [(F(47,50),F(341,1000),55),
              (F(91,100),F(414,1000),32)]:
    assert 2*a*a*(3-2*a*a)/((1-a*a)*s)<H

def midpoint(k,d,a,H):
    return (4*a*k+2)*H*d**3/(24*(k-d)**2)

assert midpoint(50,4,F(9,10),55)<13
assert midpoint(50,6,F(17,20),32)<26
assert midpoint(100,4,F(9,10),55)<6
assert midpoint(100,8,F(9,10),55)<51
assert F(383,1000)**2>F(11,75)
assert F(17,50)**2>F(23,200)
assert F(7,40)**2>F(3,100)

def coefficients(a):
    B=[sum(F((-1)**p*comb(q,p))*a**(2*p+1)/F(2*p+1)
           for p in range(q+1)) for q in range(32)]
    return [F(0)]+[4*(-1)**(q+1)*4**q*B[q]/factorial(2*q)
                   for q in range(1,32)]

def evaluate(c,d):
    y=d*d
    v=c[-1]
    for coefficient in c[-2::-1]:
        v=v*y+coefficient
    return v

a=F(9,10)
c=coefficients(a)
R=4*a*F(16**64,factorial(64))
for j in range(52,321):
    lower=evaluate(c,F(j,40))-R
    if j<=160:
        assert lower>F(8,5)
    if j>=160:
        assert lower>F(21,10)

a=F(17,20)
c=coefficients(a)
R=4*a*F(16**64,factorial(64))
for j in range(80,121):
    assert evaluate(c,F(j,20))-R>F(21,10)

a=F(23,25)
c=coefficients(a)
R=4*a*F(16**64,factorial(64))
for j in range(65,201):
    assert evaluate(c,F(j,50))-R>F(177,100)

u=F(47,50)
s=F(341,1000)
for d,mu,bound in [(4,96,1),(8,92,6)]:
    assert F(d**3,3*mu)*u**3/s + F(d**3,6*mu**2)*55 < bound

print('PASS: sharp_centered_low_frequency_proof.md', flush=True)

# sharp_disk_remainder_proof.md
from fractions import Fraction as Q
from math import isqrt

den = 1000
B = Q(0)
C = Q(0)
for p in range(1, 33):
    a = Q(1, 3*p) + Q(33-p, 1089)  # strictly above a_p
    z = isqrt(p*den*den)
    lo = Q(z, den)
    hi = Q(z+1, den)
    assert lo*lo <= p < hi*hi
    B += a*(4*hi + 8/lo)
    C += a*(p+3)
assert B < Q(269, 10) < 27
assert C < Q(217, 10) < 22

print('PASS: sharp_disk_remainder_proof.md', flush=True)
