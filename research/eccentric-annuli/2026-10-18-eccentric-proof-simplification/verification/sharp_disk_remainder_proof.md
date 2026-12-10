# Explicit disk Weyl remainder beyond frequency 65536

## Statement

Let `D(t)` count the Dirichlet eigenvalues of the unit disk at frequency at most `t`, including equality and angular multiplicity. Put

\[
E_D(t)=D(t)-\frac{t^2}{4}+\frac t2.
\]

Then, for every real `t >= 65536`,

\[
\boxed{\displaystyle
|E_D(t)|\le \frac{t}{28}+27\sqrt t+13t^{1/3}+27
<\frac{3t}{20}.}
\tag{1}
\]

The only external analytic inputs are the previously checked FLPS Bessel-phase enclosure in (2), and Vaaler's trigonometric approximation to the sawtooth function, stated explicitly in (10). All subsequent constants are proved below. In particular, this proof uses a fixed trigonometric degree 32; it has no unspecified asymptotic constants.

## 1. The action function and the phase enclosure

For `0 <= u <= t`, define

\[
g_t(u)=\frac{\sqrt{t^2-u^2}-u\arccos(u/t)}{\pi}.
\]

Extend it by zero for `u >= t`. Let `b_m(t)` be the increasing continuous Hankel phase normalized as in the route manuscript, so that the number of positive zeros of `J_m` at most `t` is `floor(b_m(t))`. For `0 <= m < t`, the FLPS enclosure is

\[
0\le d_m(t):=g_t(m)+\frac14-b_m(t)
\le
\min\left\{g_t(m)+\frac14,
\frac{3t^2+2m^2}{24\pi(t^2-m^2)^{3/2}}\right\}.
\tag{2}
\]

The non-singular part of this assertion extends to `m=t` by continuity. Write `w_0=1` and `w_m=2` for positive integer `m`. With `n=floor(t)`,

\[
D(t)=\sum_{m=0}^{n}w_m\lfloor b_m(t)\rfloor.
\tag{3}
\]

There are no omitted zeros: the radial variational principle gives the first frequency in angular order `m` strictly greater than `m`.

The elementary action identities are

\[
g_t'(u)=-\frac{\arccos(u/t)}\pi,
\qquad
g_t''(u)=\frac1{\pi\sqrt{t^2-u^2}},
\qquad
2\int_0^t g_t(u)\,du=\frac{t^2}{4}.
\]

For later use, define

\[
G(t)=g_t(0)+2\sum_{m\ge1}g_t(m).
\]

The composite trapezoid formula for the convex function `g_t`, extended by zero, gives

\[
0\le G(t)-\frac{t^2}{4}\le\frac18.
\tag{4}
\]

Indeed, on each unit interval its trapezoid error is the integral of `g_t''(u)` against the nonnegative kernel `frac(u)(1-frac(u))/2`, bounded by `1/8`. The integral of `g_t''` on the positive half line is `g_t'(infinity)-g_t'(0)=1/2`. Multiplying the trapezoid error by two proves (4). The singularity at `u=t` is integrable, and the extended first derivative is continuous there.

### A bound on the total weighted phase deficit

For all `t >= 1`,

\[
\sum_{m=0}^{\lfloor t\rfloor}w_m d_m(t)
\le 3t^{1/3}+3.
\tag{5}
\]

Here is a proof with room in the constant. Set `h=t^(1/3)` and `s=t-h`. On `0<=u<=s`, the second expression in (2) is positive and increasing, and its integral is

\[
\int_0^s\frac{3t^2+2u^2}{24\pi(t^2-u^2)^{3/2}}\,du
=\frac1{24\pi}\left(
\frac{5s}{\sqrt{t^2-s^2}}-2\arcsin(s/t)\right)
\le\frac5{24\pi}t^{1/3}.
\]

Its endpoint value is at most `5/(24*pi)`, because `t^2-s^2 >= th`. Summing an increasing function below its integral plus endpoint, and bounding all weights by two, gives a bulk contribution at most

\[
\frac5{12\pi}(t^{1/3}+1)<\frac16(t^{1/3}+1).
\]

For `s<m<=t`, use

\[
g_t(m)=\frac1\pi\int_m^t\arccos(u/t)\,du
\le\frac4{3\pi}\frac{(t-m)^{3/2}}{\sqrt t}
\le\frac4{3\pi}.
\]

The inequality `arccos(x)<=2 sqrt(1-x)` follows by integrating `1/sqrt(1-x^2)<=1/sqrt(1-x)` from `x` to one. Thus `d_m<=g_t(m)+1/4<3/4`. There are at most `h+1` such integers, and their total weighted contribution is at most `3(h+1)/2`. Adding these estimates actually gives less than `5(h+1)/3`, and therefore proves the weaker stated bound (5).

## 2. An explicit exponential-sum estimate

For any integer `0<=M<t`, put

\[
S_p(t,M)=\sum_{m=0}^{M}\exp(2\pi i p g_t(m)).
\]

For every positive integer `p` satisfying `p<pi^2*t/4`,

\[
\boxed{\displaystyle
|S_p(t,M)|\le 2\sqrt{pt}+4\sqrt{t/p}+\frac p2+1.}
\tag{6}
\]

### The elementary first-derivative estimate

Suppose a phase `F` on an integer interval has consecutive increments increasing within `[2*pi*eta, 2*pi*(1-eta)]` modulo a fixed multiple of `2*pi`, where `0<eta<1/2`. Then

\[
\left|\sum_m e^{iF(m)}\right|
\le\cot\left(\frac{\pi\eta}{2}\right)
\le\frac2{\pi\eta}.
\tag{7}
\]

For completeness, write `z_m=exp(iF(m))`, `theta_m=F(m+1)-F(m)` modulo the fixed multiple, and

\[
C_m=\frac1{e^{i\theta_m}-1}
=-\frac12-\frac i2\cot(\theta_m/2).
\]

Summation by parts expresses the sum as two endpoint terms with moduli `|C_first|` and `|C_last+1|`, plus the variation of `C_m`. If `alpha=theta_first/2` and `beta=theta_last/2`, the resulting bound is

\[
\frac12(\csc\alpha+\csc\beta+\cot\alpha-\cot\beta)
=\frac12\left(\cot\frac\alpha2+\tan\frac\beta2\right)
\le\cot\frac{\pi\eta}{2}.
\]

A one-point interval also satisfies (7), since the right side is at least one.

### Cutting out derivative neighborhoods

Apply this with `f(u)=p*g_t(u)` and `F=2*pi*f`. The derivative is increasing through a subinterval of `[-p/2,0]`, and

\[
f''(u)\ge\frac p{\pi t}.
\]

Remove the closed inverse images of the derivative bands `|f'(u)-q|<=eta`, with `q` integer. On `[0,M]`, there are at most `p/2+1` such intervals. Each has length at most `2*pi*eta*t/p`. Consequently, the number of removed integer points is at most

\[
\pi\eta t(1+2/p)+p/2+1.
\tag{8}
\]

The retained integer points split into blocks belonging to the complementary derivative components. On the entire derivative range `[-p/2,0]`, their number is at most `ceil(p/2)`, and hence at most `p/2+1`. The increments within a block lie between consecutive integer derivative neighborhoods, so (7) applies. Their combined contribution is at most `(p+2)/(pi*eta)`. Thus

\[
|S_p(t,M)|\le
\pi\eta t(1+2/p)+\frac{p+2}{\pi\eta}+p/2+1.
\]

Taking `eta=sqrt(p)/(pi*sqrt(t))<1/2` proves (6). This argument works for every initial partial sum, not merely the sum up to the turning point.

## 3. A fixed-degree sawtooth estimate

Use the inclusive-floor sawtooth

\[
\psi(x)=x-\lfloor x\rfloor-\frac12,
\]

whose value at an integer is `-1/2`. Fix `H=32`. For `0<u<1`, put

\[
W(u)=\pi u(1-u)\cot(\pi u)+u.
\]

One has `0<=W(u)<=1`: for `u<=1/2`, use `0<=pi*u*cot(pi*u)<=1`; for `u>=1/2`, use `W(1-u)=1-W(u)`.

Vaaler's approximation states that

\[
\psi_H(x)=-\sum_{p=1}^{H}
\frac{W(p/(H+1))}{\pi p}\sin(2\pi p x),
\]

\[
\Delta_H(x)=\frac1{2(H+1)}+
\frac1{H+1}\sum_{p=1}^{H}
\left(1-\frac p{H+1}\right)\cos(2\pi p x)
\tag{9}
\]

satisfy

\[
\Delta_H(x)\ge0,
\qquad |\psi(x)-\psi_H(x)|\le\Delta_H(x)
\quad\hbox{for every real }x.
\tag{10}
\]

In particular, no exclusion of integer phase values is necessary. At integers the error is exactly `1/2`, which is the value of `Delta_H` there.

A primary research source reproducing precisely this normalization is Lemma 2.2, page 344, in S. Baier and L. Zhao, *On Hecke eigenvalues at primes of the form [g(n)]*, Acta Arithmetica 158.4 (2013), DOI `10.4064/aa158-4-3`, https://www.impan.pl/shop/en/publication/transaction/download/product/82887 . Its stated source is J. D. Vaaler, *Some extremal functions in Fourier analysis*, Bulletin of the American Mathematical Society (N.S.) 12 (1985), 183–216, DOI `10.1090/S0273-0979-1985-15349-2`.

For every real shift `v`, positive weights and (10) imply

\[
\left|\sum_{m=0}^{M}w_m\psi(g_t(m)+v)\right|
\le\frac{2M+1}{66}
+\sum_{p=1}^{32}a_p\left|\sum_{m=0}^{M}w_m e^{2\pi i p g_t(m)}\right|,
\tag{11}
\]

where

\[
a_p=\frac1{\pi p}+\frac{33-p}{1089}.
\]

The weighted exponential sum is twice `S_p(t,M)` minus its zeroth-order term. By (6),

\[
\left|\sum_{m=0}^{M}w_m e^{2\pi i p g_t(m)}\right|
\le (4\sqrt p+8/\sqrt p)\sqrt t+p+3.
\tag{12}
\]

The following explicit coefficient bounds hold:

\[
\sum_{p=1}^{32}a_p(4\sqrt p+8/\sqrt p)<27,
\qquad
\sum_{p=1}^{32}a_p(p+3)<22.
\tag{13}
\]

Here is a reproducible exact rational certificate, using only `pi>3`. It employs integer square roots to give outward rational bounds on each `sqrt(p)`. No floating-point evaluations occur.

```python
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
```

Therefore, whenever `2M+1<=2t` and `t>=65536`, (11) yields the uniform-in-shift estimate

\[
\left|\sum_{m=0}^{M}w_m\psi(g_t(m)+v)\right|
\le \frac t{33}+27\sqrt t+22.
\tag{14}
\]

The condition on `p` in (6) is automatic for `1<=p<=32` in this range.

## 4. Comparing the true count to the action lattice

Set

\[
h=10t^{1/3},\qquad M=\lfloor t-h\rfloor,\qquad
n=\lfloor t\rfloor,\qquad a_m=g_t(m)+\frac14.
\]

For `t>=65536`, `M>=0` and `2M+1<=2t`. On the bulk `m<=M`, (2) gives

\[
0\le a_m-b_m(t)
\le\frac5{24\pi\,10^{3/2}}<\frac1{400}=:\varepsilon.
\tag{15}
\]

Indeed, `t^2-m^2>=(t-m)t>=10t^(4/3)`. The displayed numerical inequality already follows from `pi>3` and `sqrt(10)>3`, which give an upper bound `1/432<1/400`.

Consequently, for `m<=M`,

\[
\lfloor a_m-\varepsilon\rfloor
\le\lfloor b_m(t)\rfloor\le\lfloor a_m\rfloor.
\tag{16}
\]

On the remaining angular orders `M<m<=n`, the elementary floor bounds give

\[
a_m-d_m-1\le\lfloor b_m(t)\rfloor\le a_m.
\tag{17}
\]

Use the common baseline

\[
C(t)=\sum_{m=0}^{n}w_m(a_m-1/2)
=G(t)-\frac{2n+1}{4}.
\]

In the upper inequality in (16), the deviation from this baseline is `-psi(a_m)`; in the lower inequality it is `-epsilon-psi(a_m-epsilon)`. In (17), the upper deviation is at most `1/2`, and the lower deviation is at least `-d_m-1/2`. Thus (14), (5), and `n-M<=10t^(1/3)+1` imply

\[
|D(t)-C(t)|
\le \left(\frac1{33}+\frac1{200}\right)t
+27\sqrt t+13t^{1/3}+26.
\tag{18}
\]

More explicitly: the contributions are the sawtooth bound `t/33+27 sqrt(t)+22`, the bulk shift `epsilon*(2M+1)<=t/200`, the total phase deficit `3t^(1/3)+3`, and half the tail weight `n-M<=10t^(1/3)+1`.

By (4), if `theta=t-floor(t)` then

\[
C(t)-\left(\frac{t^2}{4}-\frac t2\right)
=\left(G(t)-\frac{t^2}{4}\right)+\frac\theta2-\frac14
\in[-1/4,3/8].
\tag{19}
\]

Since `1/33+1/200<1/28`, combining (18) and (19) proves the first inequality in (1).

Finally, for `t>=65536`, one has `sqrt(t)>=256`, `t^(2/3)>1600`, and `27/t<1/2000`. Hence

\[
\frac{|E_D(t)|}{t}
<\frac1{28}+\frac{27}{256}+\frac{13}{1600}+\frac1{2000}
=\frac{33557}{224000}
<\frac3{20}.
\]

This proves (1) for every real frequency in the stated half line, including disk eigenfrequencies.
