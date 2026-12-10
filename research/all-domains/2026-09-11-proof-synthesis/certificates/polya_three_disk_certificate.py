#!/usr/bin/env python3
"""Exact certificate: three unit Dirichlet disks, equilateral separation 3.

At k=13/5 the unwrapped exterior spectral shift satisfies
    d/dk xi_K(k*k) < -4.
This is NOT a counterexample to Polya. It disproves energy monotonicity.

All accepted bounds use integer/fraction interval arithmetic. NumPy supplies
only a candidate inverse; an exact residual check validates it. No floating
special function, phase unwrapping, or unchecked angular truncation is used.
The analytic infinite-tail argument is in polya_phase_hessian_attempt.tex.

Usage: python polya_three_disk_certificate.py
Requires NumPy. Writes no files. Plain Python integers implement intervals.
"""
from __future__ import annotations

import math
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')
from fractions import Fraction as F
import numpy as np

PREC = 384
SCALE = 1 << PREC
N = 30
TERMS = 160


def ceildiv(a: int, b: int) -> int:
    if b <= 0:
        raise ValueError('Positive divisor required')
    return -((-a) // b)


class RI:
    """Closed real interval with endpoints on a fixed dyadic grid."""
    __slots__ = ('lo', 'hi')

    def __init__(self, value=0, hi=None, *, scaled=False):
        if scaled:
            self.lo, self.hi = int(value), int(hi)
        elif isinstance(value, RI):
            self.lo, self.hi = value.lo, value.hi
        else:
            q = F(value)
            self.lo = q.numerator * SCALE // q.denominator
            self.hi = ceildiv(q.numerator * SCALE, q.denominator)
        if self.lo > self.hi:
            raise ArithmeticError('Invalid interval')

    def __add__(self, other):
        b = RI(other)
        return RI(self.lo + b.lo, self.hi + b.hi, scaled=True)
    __radd__ = __add__

    def __neg__(self):
        return RI(-self.hi, -self.lo, scaled=True)

    def __sub__(self, other):
        return self + (-RI(other))

    def __rsub__(self, other):
        return RI(other) + (-self)

    def __mul__(self, other):
        b = RI(other)
        p = (self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi)
        return RI(min(p)//SCALE, ceildiv(max(p), SCALE), scaled=True)
    __rmul__ = __mul__

    def reciprocal(self):
        if self.lo <= 0 <= self.hi:
            raise ZeroDivisionError('Interval contains zero')
        if self.hi < 0:
            return -((-self).reciprocal())
        return RI(SCALE*SCALE//self.hi,
                  ceildiv(SCALE*SCALE, self.lo), scaled=True)

    def __truediv__(self, other):
        return self * RI(other).reciprocal()

    def __rtruediv__(self, other):
        return RI(other) * self.reciprocal()

    def square(self):
        vals = (self.lo*self.lo, self.hi*self.hi)
        lower = 0 if self.lo <= 0 <= self.hi else min(vals)
        return RI(lower//SCALE, ceildiv(max(vals), SCALE), scaled=True)

    def abs_upper(self):
        return max(abs(self.lo), abs(self.hi))

    def enlarge(self, radius):
        q = RI(radius).abs_upper()
        return RI(self.lo-q, self.hi+q, scaled=True)

    def midpoint(self):
        return (self.lo+self.hi)//2

    def display(self):
        # Display only; no floating output is used as an accepted bound.
        return (float(F(self.lo, SCALE)), float(F(self.hi, SCALE)))

    def lt(self, rational):
        q = F(rational)
        return self.hi*q.denominator < q.numerator*SCALE


class CI:
    __slots__ = ('re', 'im')
    def __init__(self, re=0, im=0):
        if isinstance(re, CI):
            self.re, self.im = re.re, re.im
        else:
            self.re, self.im = RI(re), RI(im)

    def __add__(self, other):
        b = CI(other)
        return CI(self.re+b.re, self.im+b.im)
    __radd__ = __add__

    def __neg__(self):
        return CI(-self.re, -self.im)

    def __sub__(self, other):
        return self + (-CI(other))

    def __mul__(self, other):
        b = CI(other)
        return CI(self.re*b.re-self.im*b.im,
                  self.re*b.im+self.im*b.re)
    __rmul__ = __mul__

    def reciprocal(self):
        den = self.re.square()+self.im.square()
        return CI(self.re/den, -self.im/den)

    def __truediv__(self, other):
        return self * CI(other).reciprocal()

    def abs2(self):
        return self.re.square()+self.im.square()


def log_fraction(q: F, count: int = 300) -> RI:
    """Atanh series with an explicit geometric tail, q>0."""
    if q <= 0:
        raise ValueError('Log requires positive argument')
    t = (q-1)/(q+1)
    power = RI(t)
    factor = RI(t*t)
    out = RI(0)
    for j in range(count):
        out += power/F(2*j+1)
        power *= factor
    tail = 2*abs(t)**(2*count+1)/((2*count+1)*(1-t*t))
    return (2*out).enlarge(tail)


def atan_fraction(q: F, count: int = 120) -> RI:
    out, term = RI(0), RI(q)
    for j in range(count):
        out += term/F(2*j+1)
        term *= -q*q
    return out.enlarge(abs(q)**(2*count+1)/F(2*count+1))


def bernoulli_numbers(count: int) -> list[F]:
    # B_1=-1/2 convention. The even values enter Euler--Maclaurin.
    result = [F(1)]
    for m in range(1, count+1):
        result.append(-sum(F(math.comb(m+1,j))*result[j]
                           for j in range(m))/F(m+1))
    return result


def constants() -> tuple[RI, RI, RI]:
    pi = 16*atan_fraction(F(1,5))-4*atan_fraction(F(1,239))
    root = math.isqrt(3*SCALE*SCALE)
    sqrt3 = RI(root, root+1, scaled=True)
    count, p = 1024, 32
    harmonic = sum((F(1,j) for j in range(1,count+1)), F(0))
    bern = bernoulli_numbers(2*p)
    gamma = RI(harmonic)-10*log_fraction(F(2))-F(1,2*count)
    for j in range(1,p):
        gamma += bern[2*j]/F(2*j*count**(2*j))
    # Euler--Maclaurin remainder using |B_2p({x})| <= 4(2p)!/6^(2p).
    error = F(4*math.factorial(2*p-1), (6*count)**(2*p))
    gamma = gamma.enlarge(error)
    if not (pi.lt(F(22,7)) and (-pi).lt(-3)):
        raise ArithmeticError('Pi interval check')
    return pi, gamma, sqrt3


def bessel_j(order: int, x: F) -> RI:
    a = x/2
    term = RI(a**order/F(math.factorial(order)))
    total = RI(0)
    for j in range(TERMS):
        total += term
        term *= -a*a/F((j+1)*(order+j+1))
    first = abs(a)**(order+2*TERMS)/F(
        math.factorial(TERMS)*math.factorial(order+TERMS))
    # Beyond TERMS the absolute term ratio is <1/2 at both arguments.
    if a*a/F((TERMS+1)*(order+TERMS+1)) >= F(1,2):
        raise ArithmeticError('Bessel tail ratio')
    return total.enlarge(2*first)


def bessel_y_low(order: int, x: F, jvalue: RI,
                 pi: RI, gamma: RI) -> RI:
    """DLMF 10.8.1 for order 0 or 1, with explicit series tail."""
    a = x/2
    harm = [F(0)]
    for j in range(1,TERMS+order+1):
        harm.append(harm[-1]+F(1,j))
    term = RI(a**order/F(math.factorial(order)))
    series = RI(0)
    for j in range(TERMS):
        series += term*(harm[j]+harm[j+order])
        term *= -a*a/F((j+1)*(j+order+1))
    first = (abs(a)**(order+2*TERMS)
             * (harm[TERMS]+harm[TERMS+order])
             / F(math.factorial(TERMS)*math.factorial(TERMS+order)))
    # Harmonic factor grows by less than 2 from one term to the next.
    if 2*a*a/F((TERMS+1)*(TERMS+order+1)) >= F(1,2):
        raise ArithmeticError('Y tail ratio')
    series = series.enlarge(2*first)
    finite = sum((F(math.factorial(order-r-1), math.factorial(r))
                  * a**(2*r-order) for r in range(order)),F(0))
    return (2*(log_fraction(a)+gamma)*jvalue-finite-series)/pi


def hankels(x: F, maximum: int, pi: RI, gamma: RI) -> list[CI]:
    js = [bessel_j(n,x) for n in range(maximum+1)]
    ys = [bessel_y_low(n,x,js[n],pi,gamma) for n in (0,1)]
    for n in range(1,maximum):
        ys.append(F(2*n)/x*ys[n]-ys[n-1])
    return [CI(js[n],ys[n]) for n in range(maximum+1)]


def signed(hs: list[CI], n: int) -> CI:
    value = hs[abs(n)]
    return -value if n<0 and n%2 else value


def real_fixed(q: RI, n: int) -> tuple[int,int]:
    m = q.midpoint()
    radius = max(m-q.lo, q.hi-m)
    return m, radius


def matrix_intervals(pi: RI, gamma: RI, sqrt3: RI):
    k, d = F(13,5), F(3)
    h = hankels(k,N,pi,gamma)
    far = hankels(d*k,2*N+1,pi,gamma)
    for q in (30,31):
        norm2 = (pi*F((d*k/2)**q,math.factorial(q-1))).square()*far[q].abs2()
        if not norm2.lt(F(81,25)):
            raise ArithmeticError('Hankel large-order seed failed')
    if not CI(0,-2).__truediv__(CI(pi*k)*h[0]*h[0]).abs2().lt(4):
        raise ArithmeticError('t0 derivative bound failed')
    t = [CI(h[n].re)/h[n] for n in range(N+1)]
    tp = [CI(0,-2)/(CI(pi*k)*h[n]*h[n]) for n in range(N+1)]
    bsum = sum((2/(pi*h[n].abs2())*(1 if n==0 else 2)
                for n in range(N+1)),RI(0))
    roots = [CI(1),CI(F(1,2),sqrt3/2),CI(F(-1,2),sqrt3/2),
             CI(-1),CI(F(-1,2),-sqrt3/2),CI(F(1,2),-sqrt3/2)]
    angles = [[0,3,-2],[0,0,-1],[1,2,0]]
    orders = list(range(-N,N+1))
    weights = [(k/2)**abs(n)/F(math.factorial(abs(n))) for n in orders]
    size = 3*len(orders)
    ar=np.empty((size,size),dtype=object);ai=np.empty_like(ar)
    dr=np.empty_like(ar);di=np.empty_like(ar)
    max_error_a=max_error_d=0
    for row in range(size):
        i,mi=divmod(row,len(orders));m=orders[mi]
        for col in range(size):
            j,ni=divmod(col,len(orders));n=orders[ni]
            if i==j:
                av=CI(1 if row==col else 0); dv=CI(0)
            else:
                q=n-m; phase=roots[(q*angles[i][j])%6]
                uv=signed(far,q)*phase
                up=(signed(far,q-1)-signed(far,q+1))*F(d,2)*phase
                rat=weights[ni]/weights[mi]
                av=t[abs(m)]*uv*rat
                dv=(tp[abs(m)]*uv+t[abs(m)]*up)*rat
            ar[row,col],er=real_fixed(av.re,size)
            ai[row,col],ei=real_fixed(av.im,size)
            dr[row,col],fr=real_fixed(dv.re,size)
            di[row,col],fi=real_fixed(dv.im,size)
            max_error_a=max(max_error_a,er,ei)
            max_error_d=max(max_error_d,fr,fi)
    return ar,ai,dr,di,max_error_a,max_error_d,bsum


def sumsq(ar,ai) -> int:
    return sum(int(x)*int(x)+int(y)*int(y)
               for x,y in zip(ar.flat,ai.flat))


def upper_sqrt_fraction(numerator: int, denominator: int) -> F:
    """An upper dyadic bound for sqrt(numerator)/denominator."""
    root=math.isqrt(numerator)
    if root*root != numerator:
        root+=1
    return F(root,denominator)


def verify_matrix(ar,ai,dr,di,ea,ed,bsum,pi: RI) -> None:
    size=ar.shape[0]
    af=np.array([[complex(float(F(ar[i,j],SCALE)),float(F(ai[i,j],SCALE)))
                  for j in range(size)] for i in range(size)])
    candidate=np.linalg.inv(af)  # Used only to propose exact dyadic entries.
    QPREC=160; QSC=1<<QPREC
    qr=np.empty(ar.shape,dtype=object);qi=np.empty_like(qr)
    for i in range(size):
        for j in range(size):
            for z,out in ((candidate[i,j].real,qr),(candidate[i,j].imag,qi)):
                a,b=float(z).as_integer_ratio()
                out[i,j]=(a*QSC)//b
    qnorm=upper_sqrt_fraction(sumsq(qr,qi),QSC)
    if qnorm >= F(101,2):
        raise ArithmeticError('Candidate inverse norm exceeded 50.5')
    # Exact integer matrix products; this is the decisive inverse validation.
    rr=qr@ar-qi@ai
    ri=qr@ai+qi@ar
    denominator=QSC*SCALE
    for i in range(size):
        rr[i,i]-=denominator
    residual=upper_sqrt_fraction(sumsq(rr,ri),denominator)
    error_a=F(2*size*ea,SCALE)  # sqrt(2) < 2
    error_d=F(2*size*ed,SCALE)
    residual+=qnorm*error_a
    if residual >= F(1,10**8):
        raise ArithmeticError('Exact inverse residual is not below 1e-8')
    if qnorm/(1-residual) >= 51:
        raise ArithmeticError('True inverse norm not below 51')
    dnorm=upper_sqrt_fraction(sumsq(dr,di),SCALE)+error_d
    if dnorm >= 11:
        raise ArithmeticError('Derivative matrix norm not below 11')
    tr_im=sum(int(qr[i,j])*int(di[j,i])+int(qi[i,j])*int(dr[j,i])
              for i in range(size) for j in range(size))
    trace=RI(F(tr_im,denominator))
    # ||A^-1-Q||_F ||A'||_F and uncertainty of A'.
    trace=trace.enlarge(51*residual*dnorm+qnorm*error_d)
    finite=(3*bsum/F(13,5)+trace)/pi
    if not finite.lt(F(-22,5)):
        raise ArithmeticError('Finite phase derivative upper bound failed')
    print('Certified finite-matrix facts:')
    print('  ||A^-1|| < 51; ||Aprime||_F < 11; exact residual < 1e-8')
    print('  finite phase derivative < -22/5')
    print('  enclosing interval (decimal display only):',finite.display())


def verify_tails() -> None:
    r=F(4,9);rho=F(2,3);k=F(13,5);C=F(3)
    S0=(1+r)/(1-r);S1=2*r/(1-r)**2;S2=2*r*(1+r)/(1-r)**3
    T0=2/(1-r)
    T1=2*(F(N+1)/(1-r)+r/(1-r)**2)
    T2=2*(F((N+1)**2)/(1-r)+2*(N+1)*r/(1-r)**2+r*(1+r)/(1-r)**3)
    e0sq=12*C*C*S0*T0*r**(N+1)
    e1sq=(4*C/k)**2*12*(T2*S0+2*T1*S1+T0*S2)*r**(N+1)
    if not e0sq < F(1,9000)**2:
        raise ArithmeticError('HS tail bound failed')
    if not e1sq < F(3,500)**2:
        raise ArithmeticError('Derivative HS tail bound failed')
    e=F(51,9000)
    ep=51*F(3,500)+51**2*11*F(1,9000)
    # Tr(E)=Tr(Eprime)=0 eliminates the first-order error. pi > 3.
    correction=e*ep/(3*(1-e))
    if correction >= F(1,100):
        raise ArithmeticError('Relative log-derivative error bound failed')
    a=(k/2)**(N+1)/F(math.factorial(N+1))
    disk_tail=12/k*(N+1)**2*a*a/(1-(k/2)**2/F((N+1)**2))
    if disk_tail >= F(1,10000):
        raise ArithmeticError('Disk derivative tail bound failed')
    # log(5/3)> 2(1/4+1/(3*4^3)) > s^2/(4*30).
    if not 2*(F(1,4)+F(1,3*4**3)) > F(39,5)**2/F(4*30):
        raise ArithmeticError('Large-order product bound failed')
    if not F(-22,5)+F(1,100)+F(1,10000) < -4:
        raise ArithmeticError('Final inequality failed')
    print('Certified infinite-tail facts:')
    print('  ||A-PAP||_HS < 1/9000; derivative tail < 3/500')
    print('  relative phase-derivative error < 1/100')
    print('  omitted disk phase derivative < 1/10000')
    print('CONCLUSION: d/dk xi_K(k^2) at k=13/5 is strictly less than -4.')


def main() -> None:
    print('Constructing exact dyadic enclosures for constants and Bessel data...',flush=True)
    pi,gamma,sqrt3=constants()
    print('Building the 183 by 183 relative boundary matrix...',flush=True)
    values=matrix_intervals(pi,gamma,sqrt3)
    print('Validating the candidate inverse by exact integer products...',flush=True)
    verify_matrix(*values,pi)
    verify_tails()


if __name__=='__main__':
    main()
