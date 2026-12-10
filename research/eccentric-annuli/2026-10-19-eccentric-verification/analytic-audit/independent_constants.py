"""Independent exact checks of the quantitative analytic proof.

Run: python3 independent_constants.py
Only Python integer/rational arithmetic is used for acceptance. Decimal-looking
output is reporting, not an acceptance condition. The coefficients of the
centered polynomial are formed in powers of d, then shifted, independently of
the maintained checker's direct formula in powers of h.
"""
from fractions import Fraction as Q
from math import comb, factorial, isqrt
import json

class Interval:
    def __init__(self, lower, upper=None):
        self.lower = Q(lower)
        self.upper = Q(lower if upper is None else upper)
        assert self.lower <= self.upper
    def __add__(self, other):
        other = lift(other)
        return Interval(self.lower + other.lower, self.upper + other.upper)
    __radd__ = __add__
    def __neg__(self):
        return Interval(-self.upper, -self.lower)
    def __sub__(self, other):
        return self + -lift(other)
    def __rsub__(self, other):
        return lift(other) + -self
    def __mul__(self, other):
        other = lift(other)
        candidates = [a*b for a in (self.lower,self.upper)
                      for b in (other.lower,other.upper)]
        return Interval(min(candidates),max(candidates))
    __rmul__ = __mul__
    def __truediv__(self, other):
        other = lift(other)
        assert other.lower*other.upper > 0
        return self * Interval(1/other.upper,1/other.lower)
    def __pow__(self, power):
        answer = Interval(1)
        for _ in range(power):
            answer *= self
        return answer

def lift(x):
    return x if isinstance(x,Interval) else Interval(x)

def square_root(x, digits=16):
    x = Q(x)
    denominator = 10**digits
    lower = isqrt(x.numerator*denominator**2//x.denominator)
    assert Q(lower,denominator)**2 <= x < Q(lower+1,denominator)**2
    return Interval(Q(lower,denominator),Q(lower+1,denominator))

def arctan(x, terms=24):
    assert 0 <= x < 1 and terms % 2 == 0
    lower = sum(Q((-1)**j,2*j+1)*x**(2*j+1) for j in range(terms))
    return Interval(lower,lower+x**(2*terms+1)/(2*terms+1))

pi = 16*arctan(Q(1,5))-4*arctan(Q(1,239))
assert Q(157,50) < pi.lower < pi.upper < Q(22,7)
r = square_root(5)
sqrt39 = square_root(39)
a = Q(19,20)
z = square_root(1-a*a)
asin = pi/2-Interval(arctan(sqrt39.lower/19).lower,
                    arctan(sqrt39.upper/19).upper)
# Even moments by polynomial integration, odd moments by elementary recurrence.
moments = []
for p in range(9):
    if p % 2 == 0:
        q = p//2
        moments.append(lift(sum(Q((-1)**j*comb(q,j),2*j+1)*a**(2*j+1)
                                for j in range(q+1))))
    elif p == 1:
        moments.append((a*z+asin)/2)
    else:
        moments.append((a*z**p+p*moments[p-2])/(p+1))
# Integrate p(2*d*sqrt(1-s^2)-2*pi); then substitute d=h+7/2.
d_coefficients = [Interval(0) for _ in range(9)]
for degree in (2,4,6,8):
    coefficient = Q(4*(-1)**(degree//2+1),factorial(degree))
    for p in range(degree+1):
        d_coefficients[p] += coefficient*comb(degree,p)*2**p*\
            (-2*pi)**(degree-p)*moments[p]
h_coefficients = [sum((d_coefficients[p]*comb(p,i)*Q(7,2)**(p-i)
                       for p in range(i,9)),Interval(0)) for i in range(9)]
required = [(Q(19,10),None),(Q(0),Q(1,5)),(Q(18,5),None),
            (-Q(9,20),-Q(11,25)),(-Q(23,20),Q(0)),(Q(0),Q(3,20)),
            (Q(13,100),None),(-Q(3,200),-Q(7,500)),(-Q(11,1000),Q(0))]
for coefficient,(lo,hi) in zip(h_coefficients,required):
    assert coefficient.lower > lo
    assert hi is None or coefficient.upper < hi

# The Bernstein conversion is exact, as are both width-range lower bounds.
power = [Q(18,5),Q(11,25),-Q(23,20),-Q(3,20),Q(13,100),Q(7,500),-Q(11,1000)]
bernstein = [sum(power[i]*2**i*Q(comb(j,i),comb(6,i)) for i in range(j+1))
             for j in range(7)]
assert min(bernstein)>Q(1,2)
h=Q(3,2)
assert Q(18,5)-Q(9,20)*h-Q(23,20)*h*h-Q(3,200)*h**5-Q(11,1000)*h**6 == Q(6291,64000)

# Derivative appendix A, including its deliberately narrow arithmetic margin.
bulk = Q(25,92)*(Q(1,144)/Q(7,5)+Q(5,3)/Q(7,5)**3+Q(5,12)/Q(7,5)**5)
assert bulk == Q(41737625,222659136) < Q(3,16)
phase_constant = Q(7,2)-Q(47,25)+Q(43,1200)+Q(3,16)+Q(13,768)
assert phase_constant == Q(35717,19200) < Q(15,8) < 3*pi.lower/5
assert Q(5,8)/(2-Q(1,144))**3 < Q(2,25)
assert Q(1,6)+Q(1,1920)/(1-Q(1,672)) < Q(21,125)
assert Q(21,125)*9/144 < Q(11,1000)

# Nonzero-shift bulk/tail estimates and all range-dependent error sums.
alpha=(8-2*r)/5
S=8*(1+r)/25
W=(7+3*r)/15
assert alpha.lower > Q(1411,2000)
assert S.upper<Q(26,25) and W.upper<Q(457,500)
assert ((2173-567*r)/750).lower>Q(6,5)
assert (Q(47,25)*alpha-W/(8*(1-Q(1,256)))).lower>Q(1211,1000)
assert Q(171,100)+Q(16,3)*Q(26,25)+Q(54,5)+6+Q(3,100)<25
assert Q(5,3)+Q(82,9)+8+6+Q(81,1000)<25
assert Q(3,2)+Q(9,2)+11+4+Q(281,1000)<22
assert Q(2430,500)+Q(39852,500**2)<Q(502,100)
assert Q(502,100)*Q(27,20)<Q(678,100)
assert (2*4*18)**2 < (Q(85,100)*500)**2*(1-Q(47,50)**2)
log_lower=sum(Q((-1)**(j+1),j*2**j) for j in range(1,7))
assert log_lower == Q(259,640)
assert Q(11,10)*log_lower-Q(5,12)>Q(1,40)
exp_lower=sum(Q(25,2)**j/factorial(j) for j in range(40))
assert exp_lower**2 > (21**2)*500**3
# This is exactly 500 * epsilon(500) < 1/7, with positivity checked.
assert 500*(Q(5,12)-log_lower)-100*log_lower < -34
assert sum(Q(34)**j/factorial(j) for j in range(21))>405*2**30

def phase_error(a,t,root_lower):
    assert root_lower**2 < 1-a*a
    return 5*a/(6*root_lower)-(a+a**3/6)/3+\
        (3+2*a*a)/(6*t*root_lower**3)
assert phase_error(Q(49,50),500,Q(497,2500))<4
assert phase_error(Q(479,500),500,Q(2867,10000))<Q(5,2)
assert phase_error(Q(97,100),195,Q(243,1000))<Q(13,4)
assert phase_error(Q(19,20),150,Q(39,125))<Q(5,2)

# Alternating cosine enclosures check the displayed inverse-cosine bounds.
def cosine_bounds(x):
    lower=sum(Q((-1)**j,factorial(2*j))*x**(2*j) for j in range(8))
    return lower,lower+x**16/factorial(16)
assert cosine_bounds(Q(83,100))[1] < Q(68,100)
assert cosine_bounds(Q(1,5))[0] > Q(98,100)
assert cosine_bounds(Q(127,100))[1] < Q(3,10)

# Fresnel and macroscopic constants.
assert Q(26408,4725)<Q(25,4)
assert Q(71,40)**2>pi.upper and Q(29,40)**2>Q(1,2)
assert 6+23+44+16+Q(6,5)<91
assert 16*Q(6,1000)<Q(31,100)**2
macro=Q(92,25)-Q(99,35)-Q(31,100)-Q(91,1000)
assert macro==Q(3153,7000)>Q(9,20)

# Disk remainder E.13 and E.1, entirely rational.
first=Q(0); second=Q(0)
for p in range(1,33):
    coefficient=Q(1,3*p)+Q(33-p,1089)
    root=square_root(p,3)
    first += coefficient*(4*root.upper+8/root.lower)
    second += coefficient*(p+3)
assert first<Q(269,10)<27 and second<Q(217,10)<22
assert Q(1,33)+Q(1,200)<Q(1,28)
disk_remainder=Q(1,28)+Q(27,256)+Q(13,1600)+Q(1,2000)
assert disk_remainder == Q(33557,224000)<Q(3,20)

# Endpoint values control the affine global assembly inequalities.
assert -Q(11,25)*500+Q(33,50)*330+1 == -Q(6,5)
assert -Q(11,25)+Q(27,50)*Q(4,5) == -Q(1,125)
assert -Q(17,50)+Q(33,50)/2 == -Q(1,100)
thin=(Q(6,5)-Q(9,25)*Q(22,7))*500-25
assert thin==Q(65,7)>0
assert Q(149,100)*200-23 == Q(27,20)*200+5
assert Q(1557,676)<Q(25,8)**2/4
assert Q(9,4)-Q(144*3+81,256*3**2)>0

# Binary64 pi endpoints used by both disk implementations are rigorous.
assert Q.from_float(3.141592653589793)<pi.lower
assert pi.upper<Q.from_float(3.1415926535897936)
assert pi.upper<Q(3141592653589794,10**15)

# Exact audit of the Euclidean floor-sum recurrence, with negative inputs.
# C's floor_div128 produces the same quotients as Python's // below.
def euclidean_floor_sum(n,m,a,b):
    qa,qb=a//m,b//m
    answer=qa*n*(n-1)//2+qb*n
    a-=qa*m; b-=qb*m
    while True:
        if a>=m:
            answer+=(n-1)*n*(a//m)//2
            a%=m
        if b>=m:
            answer+=n*(b//m)
            b%=m
        y=a*n+b
        if y<m:
            return answer
        n,b=y//m,y%m
        m,a=a,m

floor_sum_cases=0
for n in range(17):
    for m in (1,2,3,7,16):
        for a in range(-17,18):
            for b in range(-17,18):
                assert euclidean_floor_sum(n,m,a,b)==sum((a*i+b)//m for i in range(n))
                if a<0:
                    length=0 if b<0 else min(n,b//(-a)+1)
                    clipped=euclidean_floor_sum(length,m,a,b)
                    assert clipped==sum(max(0,(a*i+b)//m) for i in range(n))
                floor_sum_cases+=1
# Deliberately coarse upper bounds exceed every actual frequency/range here.
# Intercepts, individual blocks, whole counts, and Euclidean intermediates fit.
assert 4_000_000*(2**32)<2**63
assert 4_000_000*3163<2**63
assert 4_000_000*10_000_000<2**63
assert (2**32)*3164<2**127
assert 1202*(4*(2**20))**2<2**63

print(json.dumps({
    'status':'passed', 'method':'integer and Fraction arithmetic only',
    'centered_coefficient_enclosures':[[float(c.lower),float(c.upper)] for c in h_coefficients],
    'bernstein_coefficients':[str(x) for x in bernstein],
    'phase_tail_constant':str(phase_constant),
    'macroscopic_margin_lower':str(macro),
    'thin_shell_margin_lower_at_500':str(thin),
    'disk_remainder_ratio_upper':str(disk_remainder),
    'disk_binary64_pi_endpoints':'passed',
    'exact_floor_sum_comparisons':floor_sum_cases,
    'floor_sum_negative_clipping':'passed',
    'disk_and_rectangle_integer_range_checks':'passed',
    'no_parameter_sampling':True,
},indent=2))
