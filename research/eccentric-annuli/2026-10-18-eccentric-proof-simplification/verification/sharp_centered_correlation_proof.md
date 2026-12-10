# Uniform centered correlation bound

This is an internal proof for audit. It uses the phase-error and elementary summation lemmas in `sharp_nonzero_correlation_proof.md`.

## Statement

If

\[
k\ge500,\qquad \frac{13}{10}\le\delta\le\frac k4,\qquad \mu=k-\delta,
\]

then

\[
L_0(k,\mu)\ge\frac65k-25.
\tag{1}
\]

Combining this with the nonzero-shift result gives the same lower bound for `inf_ell L_ell`. The residual set in the attachment has `delta>sqrt(12/7)>13/10`, so its lower shell-width restriction is automatic.

Define the exact classical action difference

\[
G(m)=\Psi_k(m)-\Psi_\mu(m)
=\int_\mu^k2\sqrt{1-m^2/t^2}\,dt,\qquad |m|<\mu.
\tag{2}
\]

The constant terms in the two actions cancel. Its derivative is

\[
G'(m)=-2\bigl(\arcsin(m/\mu)-\arcsin(m/k)\bigr),
\]

which is nonpositive and decreasing on `m>=0`.

## 1. A useful discrete-to-continuous estimate

Suppose that an even smooth phase `F` is defined on `[-b,b]`, with nonpositive monotone derivative on `[0,b]` and `|F'|<=sigma<=pi`. Set `M=floor(b)` and `f=exp(iF)`. Euler summation, with the sawtooth argument from the nonzero-shift proof, gives

\[
\sum_{m=0}^M f(m)=\int_0^M f(u)\,du+\frac{f(0)+f(M)}2+R,
\qquad |R|\le\sigma/3.
\]

Since the full symmetric sum is twice the positive sum minus `f(0)`, writing `eta=b-M` gives

\[
\sum_{|m|\le b}f(m)-2\int_0^b f(u)\,du
=f(M)-2\int_M^b f(u)\,du+2R.
\]

Using the exact cardinality `2M+1=2b+1-2eta`, it follows that

\[
\sum_{|m|\le b}\bigl(2-2\cos F(m)\bigr)
\ge\int_{-b}^b\bigl(2-2\cos F(u)\bigr)\,du
-8-\frac{4\sigma}{3}.
\tag{3}
\]

This costs `<13` when `sigma<pi`, and `<9` when `sigma<1/10`.

## 2. Fresnel control of the exact action

The elementary primitive bound

\[
\sup_{A>0}\left|\int_0^A e^{-iv}v^{-1/2}\,dv\right|\le\frac83
\tag{4}
\]

will be used. For `A<=16/9`, the absolute integral is at most `2sqrt(A)<=8/3`. For larger `A`, the complete Fresnel integral has modulus `sqrt(pi)`, while

\[
\left|\int_A^\infty e^{-iv}v^{-1/2}\,dv\right|\le A^{-1/2}.
\]

For the tail bound, insert `v^{-1/2}=pi^{-1/2}int_0^infty s^{-1/2}exp(-sv)ds` with an Abel damping factor. Integration in `v`, followed by dominated convergence, gives

\[
\int_A^\infty e^{-iv}v^{-1/2}\,dv
=\frac{e^{-iA}}{\sqrt\pi}\int_0^\infty
\frac{e^{-As}s^{-1/2}}{s+i}\,ds.
\]

Its absolute value is at most `A^{-1/2}`. Thus for `A>=16/9` the primitive is bounded by `sqrt(pi)+3/4<8/3`.

Put `v(m)=2delta-G(m)`. Its power series for `0<=m<mu` is

\[
v(m)=\sum_{j\ge1}a_jm^{2j},\qquad a_j>0,
\qquad a_1=\frac{\delta}{k\mu}.
\]

The function

\[
h(v)=\frac{\sqrt v}{v'(m(v))}
\]

is nonincreasing. Indeed its derivative has the sign of `v'^2-2vv''`, and this expression has nonpositive power-series coefficients. For any powers `p,q>=2`, the symmetrized coefficient is

\[
pq-p(p-1)-q(q-1)=p+q-p^2-q^2+pq\le0.
\]

Also `h(0)=sqrt(kmu)/(2sqrt(delta))`. Abel integration against the nonincreasing nonnegative amplitude `h`, using (4), therefore proves

\[
\left|\int_0^b e^{iG(m)}\,dm\right|
\le\frac43\sqrt{\frac{k\mu}{\delta}},\qquad 0<b<\mu.
\tag{5}
\]

## 3. Widths `delta>=8`

Retain `|m|<=b=(49/50)mu`. On this interval `|G'|<pi`, so (3) applies. The phase enclosure from the nonzero-shift proof, integrated over these orders, has total error less than `4` at each of the two frequencies. This remains true at `mu>=375`: specifically

\[
E(49/50,t)<4\qquad(t\ge375).
\tag{6}
\]

To verify (6) directly in the formula for `E`, use `arcsin a>=a+a^3/6+3a^5/40` and `sqrt(1-a^2)>497/2500` for `a=49/50`. The resulting rational upper bound at `t=375` is `<4`.

The squared chord `2-2cos(theta)` is `2`-Lipschitz, so phase replacement costs `<16` in total. Equations (3) and (5) now give, writing `r=mu/k`,

\[
L_0(k,\mu)
\ge\left(\frac{98}{25}r-\frac{16}{3}\sqrt{\frac r\delta}\right)k-30.
\tag{7}
\]

For `3/4<=r<1` and `delta>=8`, the coefficient increases with `r`; hence it is at least

\[
\frac{147}{50}-\frac{8\sqrt3}{3\sqrt\delta}
\ge\frac{147}{50}-\frac{2\sqrt6}{3}>\frac{13}{10}.
\]

Thus `L_0>=13k/10-30>=6k/5-25` for `k>=500`.

## 4. A bounded one-dimensional integral certificate

For `13/10<=d<=8`, set

\[
I(d)=4\int_0^{19/20}\left[1-\cos\left(2d\sqrt{1-s^2}\right)\right]ds.
\]

Then

\[
I(d)>\frac53\qquad(13/10\le d\le8).
\tag{8}
\]

Here is a complete rational certificate. Let `a=19/20`, `M=31`,

\[
B_q=\int_0^a(1-s^2)^q\,ds
=\sum_{p=0}^q(-1)^p\binom qp\frac{a^{2p+1}}{2p+1},
\]

and

\[
P(d)=4\sum_{q=1}^{31}\frac{(-1)^{q+1}4^qB_qd^{2q}}{(2q)!},
\qquad
R=4a\frac{16^{64}}{64!}<4\cdot10^{-12}.
\]

Taylor's theorem (viewed as the degree-63 Taylor polynomial, whose odd coefficient is zero) gives `|I(d)-P(d)|<=R` throughout the interval. The following 68 rational inequalities hold:

\[
P(j/10)-R>199/100,\qquad j=13,14,\ldots,80.
\tag{9}
\]

They are verified by the exact-arithmetic code below. Every operation before comparison is rational, so this is not a floating-point sampling assertion. The derivative bound

\[
|I'(d)|\le8\int_0^1\sqrt{1-s^2}\,ds=2\pi<44/7
\]

then covers each full grid cell: the nearest grid point is at distance at most `1/20`, so

\[
I(d)>\frac{199}{100}-\frac{11}{35}
=\frac{1173}{700}>\frac53.
\]

```python
from fractions import Fraction as F
from math import comb, factorial
a=F(19,20); M=31
B=[sum(F((-1)**p*comb(q,p))*a**(2*p+1)/F(2*p+1)
       for p in range(q+1)) for q in range(M+1)]
c=[F(0)]+[4*(-1)**(q+1)*4**q*B[q]/factorial(2*q)
           for q in range(1,M+1)]
R=4*a*F(16**64,factorial(64))
assert R < F(4,10**12)
for j in range(13,81):
    y=F(j,10)**2
    value=c[-1]
    for coefficient in c[-2::-1]:
        value=value*y+coefficient
    assert value-R > F(199,100)
```

All 68 assertions were executed successfully. The least lower bound occurs at `j=35`; it exceeds `1.9920180028`. This decimal is diagnostic only; inequalities (9) are exact.

## 5. Widths `13/10<=delta<=8`

Put `T=(k+mu)/2=k-delta/2` and retain `|m|<=b=(19/20)T`. Since `k>=500` and `delta<=8`, one has `mu>=492` and

\[
\frac b\mu\le\frac{589}{615}<\frac{479}{500}.
\]

The integrated phase errors at `k` and `mu` are each `<5/2`, because `E(479/500,t)<5/2` for `t>=492`. This follows from the same explicit rational bounds used in the nonzero-shift proof; even the weaker lower bound `arcsin a>=a+a^3/6` suffices. Replacing the exact squared chords by those of `G` therefore costs `<10`.

We next replace `G(m)` by

\[
F(m)=2\delta\sqrt{1-(m/T)^2}.
\]

For `f_m(t)=2sqrt(1-m^2/t^2)`, direct differentiation gives

\[
|f_m''(t)|=
\frac{2u^2(3-2u^2)}{t^2(1-u^2)^{3/2}},\qquad u=m/t.
\]

On the retained interval, `|u|<=479/500`, so the numerator factor divided by `(1-u^2)^{3/2}` is less than `100`. The midpoint integration remainder gives

\[
|G(m)-F(m)|\le\frac{100\delta^3}{24\mu^2}.
\]

There are at most `(19/10)k+1` retained orders. The total squared-chord replacement cost is consequently bounded by

\[
\frac{(19k/5+2)100\delta^3}{24(k-\delta)^2}<17,
\tag{10}
\]

where the maximum over the stated range is attained at `k=500,delta=8` and is `<17`.

For the thin model phase `F`, the derivative on `[0,b]` is monotone and has magnitude at most

\[
\frac{2\delta(19/20)}{T\sqrt{1-(19/20)^2}}<\frac1{10}.
\]

Thus the sampling cost in (3) is `<9`. Its continuous integral equals `T I(delta)`, and (8) yields

\[
L_0(k,\mu)>\frac53T-10-17-9
\ge\frac53(k-4)-36.
\]

For `k>=500`, this is greater than `6k/5-25`. Together with the previous range this proves (1).
