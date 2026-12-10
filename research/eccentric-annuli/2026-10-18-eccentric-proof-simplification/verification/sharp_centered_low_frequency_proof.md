# Centered correlation at moderate frequencies

This supplements `sharp_centered_correlation_proof.md`; its exact-action Fresnel estimate and Euler sampling lemma are used below.

## Results

For `mu=k-delta`, one has

\[
\boxed{L_0(k,\mu)\ge\frac75k
\quad(k\ge100,\ 13/10\le\delta\le k/4).}
\tag{0}
\]

The proof of this strongest version is given in the final section, using the integrated midpoint estimate. The independently valid intermediate bounds are

\[
\boxed{L_0(k,\mu)\ge\frac{13}{10}k-25
\quad(k\ge50,\ 13/10\le\delta\le k/4),}
\tag{1}
\]

and the stronger estimate

\[
\boxed{L_0(k,\mu)\ge\frac32k-27
\quad(k\ge100,\ 13/10\le\delta\le k/4).}
\tag{2}
\]

In particular, the previous bound `L_0>=6k/5-25` holds already from `k=50` on the full previously stated width range.

## Common estimates

The integrated FLPS phase error at a single frequency is bounded by

\[
E(a,t)=\frac{5a}{6\sqrt{1-a^2}}-\frac{\arcsin a}{3}
+\frac{3+2a^2}{6t(1-a^2)^{3/2}},\qquad 0<a<1.
\tag{3}
\]

For an even phase with monotone derivative on the positive half interval, of magnitude at most `sigma<pi`, the squared-chord sampling loss is at most `8+4*sigma/3`.

For the exact action difference

\[
G(m)=\int_\mu^k2\sqrt{1-m^2/t^2}\,dt,
\]

the Fresnel argument already proved gives

\[
\left|\int_0^b e^{iG(m)}\,dm\right|
\le\frac43\sqrt{\frac{k\mu}{\delta}}.
\tag{4}
\]

For bounded widths put `T=k-delta/2` and retain `|m|<=aT`. The midpoint model is

\[
F(m)=2\delta\sqrt{1-(m/T)^2}.
\]

Writing `u=m/t`, the second derivative of the integrand has magnitude

\[
\frac{H(u)}{t^2},\qquad
H(u)=\frac{2u^2(3-2u^2)}{(1-u^2)^{3/2}}.
\tag{5}
\]

The function `H` increases on `[0,1)`. If `aT/mu<=u_0` and `H(u_0)<=H_0`, the midpoint and squared-chord Lipschitz estimates give total error at most

\[
R(k,\delta;a,H_0)=
\frac{(4ak+2)H_0\delta^3}{24(k-\delta)^2}.
\tag{6}
\]

For fixed parameters `a,H_0`, this decreases with `k` and increases with `delta`.

### Verified rational bounds for the constants

The bounds used below are

\[
\begin{array}{c|c}
\text{quantity}&\text{upper bound}\\ \hline
E(47/50,46)&5/2\\
E(47/50,92)&9/4\\
E(91/100,44)&2\\
E(19/20,75/2)&3\\
E(49/50,75)&51/10\\
H(47/50)&55\\
H(91/100)&32.
\end{array}
\tag{7}
\]

These are exact rational checks after substituting the lower square-root bounds `341/1000`, `414/1000`, `312/1000`, and `497/2500`, respectively, and the positive Taylor lower bounds for arcsine through degree three or five. Complete code is provided at the end.

## Integral certificates

Define

\[
I_a(d)=4\int_0^a[1-\cos(2d\sqrt{1-s^2})],ds.
\]

The bounds required are

\[
I_{9/10}(d)>3/2\quad(13/10\le d\le4),
\tag{8}
\]

\[
I_{9/10}(d)>2\quad(4\le d\le8),
\tag{9}
\]

\[
I_{17/20}(d)>19/10\quad(4\le d\le6).
\tag{10}
\]

Their exact certificate uses the degree-63 cosine Taylor polynomial. Set

\[
B_q(a)=\sum_{p=0}^q(-1)^p\binom qp\frac{a^{2p+1}}{2p+1},
\]

\[
P_a(d)=4\sum_{q=1}^{31}\frac{(-1)^{q+1}4^qB_q(a)d^{2q}}{(2q)!},
\qquad R_a=4a\frac{16^{64}}{64!}.
\]

For `d<=8`, Taylor's theorem gives `|I_a(d)-P_a(d)|<=R_a`. Exact rational evaluation proves

\[
P_{9/10}(j/40)-R_{9/10}>8/5
\quad(52\le j\le160),
\]

\[
P_{9/10}(j/40)-R_{9/10}>21/10
\quad(160\le j\le320),
\]

\[
P_{17/20}(j/20)-R_{17/20}>21/10
\quad(80\le j\le120).
\]

Since `|I_a'(d)|<=2*pi<44/7`, nearest-grid interpolation loses at most `11/140` in the first two cases, and `11/70` in the last. The resulting bounds are respectively `213/140>3/2`, `283/140>2`, and `68/35>19/10`. Thus the whole intervals in (8)–(10), not just the grid points, are covered.

## Proof of (1): `k>=50`

### Widths from `13/10` through `4`

Take `a=9/10`. Then `mu>=46` and

\[
\frac{aT}{\mu}\le\frac{108}{115}<\frac{47}{50}.
\]

By (7), the total squared-chord phase error is less than `4*(5/2)=10`. Formula (6) gives

\[
R(k,\delta;9/10,55)\le R(50,4;9/10,55)<13.
\]

The model derivative has magnitude at most `2*delta*a/(T*sqrt(1-a^2))<3/8`, so sampling costs less than nine. Equation (8) therefore yields

\[
L_0>\frac32T-10-13-9\ge\frac32k-35.
\tag{11}
\]

For `k>=50`, this is at least `13k/10-25`.

### Widths from `4` through `6`

Take `a=17/20`. Then `mu>=44` and

\[
\frac{aT}{\mu}\le\frac{799}{880}<\frac{91}{100}.
\]

The phase replacement cost is less than eight. Formula (6) gives

\[
R(k,\delta;17/20,32)\le R(50,6;17/20,32)<26.
\]

The model derivative has magnitude less than `1/2`, so sampling again costs less than nine. Equation (10) gives

\[
L_0>\frac{19}{10}T-8-26-9
\ge\frac{19}{10}k-49.
\tag{12}
\]

This is greater than `13k/10-25` for `k>=50`.

### Widths at least `6`

Retain `|m|<=(19/20)mu`. Here `mu>=3k/4>=75/2`, so by (7) phase replacement costs less than twelve. The derivative of `G` has magnitude less than `pi`, so its sampling loss is less than `8+4*pi/3`; the sum of these two losses is less than 25. Equation (4) gives

\[
L_0\ge k A_a(k,\delta)-25,
\qquad
A_a(k,\delta)=4a\left(1-\frac\delta k\right)
-\frac{16}{3}\sqrt{\frac1\delta-\frac1k},
\quad a=19/20.
\tag{13}
\]

For fixed `k`, the function `A_a(k,delta)` is concave on `0<delta<=k/4`: the derivative of its nonconstant positive contribution to `A_a'` has the sign of `4*delta-3*k`. Its minimum on `[6,k/4]` is therefore attained at an endpoint. At the first endpoint, the expression is increasing with `r=1-6/k>=22/25`, so

\[
A_a(k,6)\ge\frac{418}{125}-\frac{16}{3}\sqrt{\frac{11}{75}}
>\frac{418}{125}-\frac{16}{3}\frac{383}{1000}
=\frac{488}{375}>\frac{13}{10}.
\]

At the other endpoint,

\[
A_a(k,k/4)=\frac{57}{20}-\frac{16}{3}\sqrt{\frac3k}
>\frac{57}{20}-\frac43>\frac{13}{10},
\]

using `k>=50`. This proves the remaining range of (1).

## Proof of (2): `k>=100`

For `13/10<=delta<=8`, use `a=9/10`. Then `mu>=92`, `aT/mu<47/50`, the phase cost is below nine, and the sampling cost is below nine. Formula (6) bounds the midpoint cost by six when `delta<=4`, and by 51 when `delta<=8`. Thus (8) and (9) give respectively

\[
L_0\ge\frac32k-27,
\qquad
L_0\ge2k-77.
\]

The second bound is at least the first for `k>=100`.

For `8<=delta<=k/4`, retain `|m|<=(49/50)mu`. Since `mu>=75`, (7) bounds phase replacement by `102/5`, while sampling costs at most `8+4*pi/3`. Their sum is less than 33. Consequently

\[
L_0\ge k A_{49/50}(k,\delta)-33.
\]

The same concavity argument reduces the coefficient to endpoints. Using `k>=100`,

\[
A_{49/50}(k,8)
\ge\frac{2254}{625}-\frac{16}{3}\sqrt{\frac{23}{200}}
>\frac{2254}{625}-\frac{136}{75}>\frac74,
\]

and

\[
A_{49/50}(k,k/4)
\ge\frac{147}{50}-\frac{16}{3}\sqrt{\frac3{100}}
>\frac{147}{50}-\frac{14}{15}>\frac74.
\]

Hence `L_0>=7k/4-33>=3k/2-27` in this final range, proving (2).

## Complete exact arithmetic certificate

```python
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
```

All assertions were executed successfully.

## Further improvement available: integrated midpoint error

For use in lowering the frequency threshold further, (6) can be replaced by the sharper estimate

\[
\boxed{R_{\rm int}\le
\frac{\delta^3u^3}{3\mu\sqrt{1-u^2}}
+\frac{\delta^3 H(u)}{6\mu^2},\qquad u=\frac{aT}{\mu}<1.}
\tag{14}
\]

Indeed, `H(u)=2*(d/du)(u^3/sqrt(1-u^2))`. Bound each midpoint error by `delta^3*H(m/mu)/(24*mu^2)`, sum the increasing function by its integral plus endpoint on each half line, and multiply by the squared-chord Lipschitz constant two. This proves (14). The inequalities (1) and (2) above do not rely on this additional improvement.

## Stronger final bound: `L_0 >= 7k/5` for `k>=100`

For `13/10<=delta<=4`, retain `|m|<=(23/25)T`. Then

\[
\frac{(23/25)T}{\mu}\le\frac{1127}{1200}<\frac{47}{50},
\qquad \mu\ge96.
\]

The phase replacement cost is less than nine by (7). The model derivative has magnitude less than `1/4`, so its sampling cost is less than nine. Equation (14), using `u<47/50`, `sqrt(1-u^2)>341/1000` and `H(u)<55`, bounds its total midpoint error by

\[
\frac{4^3(47/50)^3}{3\cdot96\cdot(341/1000)}
+\frac{4^3\cdot55}{6\cdot96^2}<1.
\]

The extra integral certificate below proves

\[
I_{23/25}(d)>17/10\qquad(13/10\le d\le4).
\tag{15}
\]

Consequently,

\[
L_0>\frac{17}{10}(k-2)-9-9-1
>\frac{17}{10}k-23\ge\frac75k
\qquad(k\ge100).
\]

For `4<=delta<=8`, use the previously considered window `a=9/10`. Its phase and sampling costs are each below nine. The integrated midpoint error (14) is bounded by

\[
\frac{8^3(47/50)^3}{3\cdot92\cdot(341/1000)}
+\frac{8^3\cdot55}{6\cdot92^2}<6.
\]

Using (9) yields

\[
L_0>2(k-4)-9-9-6=2k-32\ge\frac75k.
\]

For `8<=delta<=k/4`, the proof of (2) already gives

\[
L_0\ge\frac74k-33\ge\frac75k\qquad(k\ge100).
\]

This proves (0).

To certify (15), use the same rational Taylor coefficients as above and grid `j/50`, `65<=j<=200`. Every grid lower bound exceeds `177/100`; nearest-grid interpolation loses at most `11/175`. Since

\[
\frac{177}{100}-\frac{11}{175}=\frac{239}{140}>\frac{17}{10},
\]

the whole interval is covered. The following code is appended to the previous exact certificate and has also been executed successfully:

```python
a=F(23,25)
c=coefficients(a)
R=4*a*F(16**64,factorial(64))
for j in range(65,201):
    assert evaluate(c,F(j,50))-R>F(177,100)

u=F(47,50)
s=F(341,1000)
for d,mu,bound in [(4,96,1),(8,92,6)]:
    assert F(d**3,3*mu)*u**3/s + F(d**3,6*mu**2)*55 < bound
```
