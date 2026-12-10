# Uniform nonzero-shift correlation bound

This is an internal proof for audit. It does not modify the attached research plan.

## Statement

With the notation of the attachment, for every `k >= 500`, every `mu > 0`, and every nonzero integer `ell`,

\[
L_\ell(k,\mu)\ge \frac65 k-25.
\]

The proof uses the FLPS phase enclosure already imported in the parent investigation:

\[
0\le \Psi_t(m)-\arg c_m(t)
\le e_t(m):=\frac{3+2(m/t)^2}{12t(1-(m/t)^2)^{3/2}},\qquad |m|<t,
\tag{1}
\]

where the arguments are taken with the appropriate continuous lifts (and adjusted by integer multiples of `2 pi` for negative integer orders). Here

\[
\Psi_t(u)=2\bigl(\sqrt{t^2-u^2}-u\arccos(u/t)\bigr)+\pi/2.
\]

Only the absolute-value version of (1) is used.

## 1. Circle reflection

Put

\[
Q_n(t):=\sum_{m\in\mathbb Z}\bigl(2-|c_m(t)+c_{m-n}(t)|\bigr).
\]

The evenness `c_{-m}=c_m` and pointwise minimization on the unit circle give

\[
L_\ell(k,\mu)\ge Q_{2\ell}(k).
\tag{2}
\]

Indeed, pair `m` with `2ell-m`; both inner factors equal `c_{m-ell}(mu)`. For unit complex numbers `u,v,z`,

\[
|u-z|^2+|v-z|^2\ge4-2|u+v|.
\]

Summing and dividing by two gives (2). By reflection `Q_{-n}=Q_n`; hence only positive even `n` matter. Every summand of `Q_n` is nonnegative, so angular windows can be discarded.

Write

\[
q(\phi)=2-2|\cos(\phi/2)|=2-\sqrt{4-s},\qquad s=2-2\cos\phi.
\]

We will prove `Q_n(t) >= 6t/5-25` for every positive even `n` and `t>=500`.

## 2. Three minorants

We use `q(phi) >= (1-cos(phi))/2`, i.e. `q>=s/4`, and the sharper elementary minorant

\[
q(\phi)\ge P_2(\phi):=\frac23-\frac79\cos\phi+\frac19\cos2\phi.
\tag{3}
\]

Equivalently, `2-sqrt(4-s) >= s/6+s^2/18`. For `y=sqrt(4-s)`, divide by `s` (then take the limit at `s=0`): the remaining inequality is exactly `(y-1)^2(y+4)>=0`. The sum of absolute Fourier coefficients of `P_2`, excluding the constant, is `8/9`; their sum after division by harmonic order is `5/6`; its derivative is bounded by `1`.

The main minorant is

\[
P_4(\phi)=\alpha+\sum_{h=1}^4\beta_h\cos(h\phi),
\tag{4}
\]

where, with `r=sqrt(5)`,

\[
\begin{aligned}
\alpha&=(8-2r)/5,\\
\beta_1&=-(16+2r)/25,\\
\beta_2&=(-12+7r)/25,\\
\beta_3&=(-8+3r)/25,\\
\beta_4&=(-4+2r)/25.
\end{aligned}
\]

Then

\[
P_4\le q,\quad P_4(0)=0,
\quad S:=\sum_{h=1}^4|\beta_h|=\frac{8(1+\sqrt5)}{25}<\frac{26}{25},
\]

\[
W:=\sum_{h=1}^4\frac{|\beta_h|}{h}=\frac{7+3\sqrt5}{15}<\frac{457}{500},
\qquad
\|P_4'\|_\infty\le\sum_{h=1}^4h|\beta_h|=\frac{3\sqrt5}{5}<\frac{27}{20}.
\tag{5}
\]

For a proof of the minorant, set `x=1-cos(phi)` and

\[
F(x)=\frac{2-\sqrt{4-2x}}{x}=\frac2{2+\sqrt{4-2x}},\qquad 0\le x\le2.
\]

Let `H` be the cubic Hermite interpolant of `F` at the two double nodes

\[
x_\pm=(5\pm\sqrt5)/4.
\]

The power series of `F` at zero has positive coefficients, so `F^{(4)}>0` on `[0,2)`. The Hermite remainder is nonnegative: `(F-H)(x)=F^{(4)}(xi)(x-x_-)^2(x-x_+)^2/4!`. Thus `xH(x)<=xF(x)=q(phi)`, with continuity at `x=2`. Expanding `xH(x)` gives (4). For direct checking,

\[
H(x)=\left(8-\frac{17r}{5}\right)+\left(\frac{26r-56}{5}\right)x
+\left(\frac{160-76r}{25}\right)x^2
+\left(\frac{16r-32}{25}\right)x^3.
\]

## 3. Integrated phase errors and evanescent tails

If `0<a<1`, monotonicity of `e_t(u)` for positive `u` gives

\[
\sum_{|m|\le at}e_t(m)
\le E(a,t):=\frac{5a}{6\sqrt{1-a^2}}-\frac{\arcsin a}{3}
+\frac{3+2a^2}{6t(1-a^2)^{3/2}}.
\tag{6}
\]

We use the following elementary consequences:

\[
E(49/50,t)<4,\qquad E(479/500,t)<5/2\qquad(t\ge500).
\tag{7}
\]

The first follows already from `arcsin a>=a` and `sqrt(99)>497/50`. For the second use `arcsin a>=a+a^3/6`, `sqrt(1-(479/500)^2)>2867/10000`, and `(3+2a^2)/(12(1-a^2)^{3/2})<18`. These are rational inequalities after squaring the positive square roots.

The Bessel generating contour of radius `3/2` gives, for integers `nu >= 11t/10`,

\[
|J_\nu(t)|\le (3/2)^{-\nu}e^{5t/12}\le e^{-t/40}.
\]

Here `(11/10)log(3/2)-5/12>1/40`; the alternating series of `log(1+1/2)` proves it. Nicholson's integral gives the uniform lower bound

\[
J_\nu(t)^2+Y_\nu(t)^2\ge\frac2{\pi t}\left(1-\frac1{8t^2}\right).
\]

Consequently,

\[
|c_\nu(t)-1|\le\varepsilon(t):=3\sqrt t\,e^{-t/40},\qquad \nu\ge11t/10,
\qquad t\varepsilon(t)<1/7\quad(t\ge500).
\tag{8}
\]

The last function is decreasing for `t>=500`, and the value at 500 is `<1/7` (e.g. bound `exp(25/2)` from below by its positive Taylor series). Negative orders follow by evenness.

## 4. Exponential-sum bounds

If the increments of a real sequence `F(m)` are monotone and lie in `[lambda,2pi-kappa]`, where `0<lambda,kappa<=pi`, then

\[
\left|\sum e^{iF(m)}\right|\le1+\frac2\lambda+\frac2\kappa.
\tag{9}
\]

If all increments lie in `[lambda,pi]`, the sharper bound `1+2/lambda` holds. These follow by summation by parts with

\[
\frac1{e^{iu}-1}=-\frac12-\frac i2\cot(u/2).
\]

For the common-bulk phase

\[
\phi(m)=\Psi_t(m)-\Psi_t(m-n),
\]

one has

\[
\phi'(m)=2\left(\arccos\frac{m-n}{t}-\arccos\frac mt\right)\ge2n/t.
\]

On the intersection of the two bulk intervals, this derivative decreases up to `n/2` and increases thereafter. Splitting the integer set at `floor(n/2)` gives two monotone-increment sums. If a harmonic `h phi` stays below `2pi-kappa`, (9) therefore gives

\[
|S_h|:=\left|\sum_Ie^{ih\phi(m)}\right|
\le2+\frac{2t}{hn}+\frac4\kappa.
\tag{10}
\]

When the harmonic increments are at most `pi`, omit `4/kappa`.

For a single bulk phase, `Psi_t'(m)+2pi` lies in `[2 arccos(a),2pi-2 arccos(a)]`. With `a=49/50`, `2 arccos(a)>2/5`, so on any bulk interval

\[
\left|\sum e^{i\Psi_t(m)}\right|<11.
\tag{11}
\]

On an interval contained in the negative half of the bulk, its increments are at most `pi`, so the right side improves to `6`.

We also need a sum-to-integral bound. If `F'` has one sign, is monotone, and `|F'|<=sigma<=pi` on an integer interval `[A,B]`, then

\[
\left|\sum_{m=A}^Be^{iF(m)}-\int_A^Be^{iF(u)}\,du\right|\le1+\sigma/3.
\tag{12}
\]

Euler summation writes the difference as the two half endpoint values plus `integral psi(u) iF'(u)e^{iF(u)}du`. Expand the sawtooth in Fourier series. For a nonzero Fourier integer `p`, integration by parts with phase `F+2pi p u` and the monotonicity of `F'/(F'+2pi p)` bounds the relevant integral by `2sigma/(2pi|p|-sigma)`. Summing absolute bounds gives

\[
\frac{2\sigma}{\pi}\sum_{p\ge1}\frac1{p(2\pi p-\sigma)}\le\sigma/3.
\]

All resulting Fourier estimates are absolutely summable. One may first use finite Fourier sums (or Abel factors) and then pass to the limit. A noninteger endpoint costs at most one more. For an even real cosine sum obtained by reflecting a positive-half phase, (12) consequently gives an error `<6` whenever `sigma<1`.

## 5. Three disjoint angular windows

Set `a=49/50`, `b=11/10`, `z=n/t`, and retain

\[
\begin{aligned}
I&=[n-at,at]\cap\mathbb Z &&\text{if }n\le2at,\\
O&=[-at,\min(at,n-bt)]\cap\mathbb Z,\\
P&=[\max(n-at,bt),n+at]\cap\mathbb Z.
\end{aligned}
\]

An interval with upper endpoint below its lower endpoint is empty. These three sets are disjoint. On `I` both phases are in the bulk. On `O` the first factor is in the bulk and the second is evanescent. On `P` the roles reverse. Their continuous lengths are

\[
d_I=(2at-n)_+,
\qquad d_O=d_P=\min\{\max\{n-(b-a)t,0\},2at\}.
\tag{13}
\]

Each integer cardinality is at least its continuous length minus one, and at most that length plus one.

On `O` and `P` we always retain only `s/4`. Replacing its exact relative phase by the single bulk phase costs at most half the corresponding bulk phase error plus `epsilon/2` per order. On `I`, the cost for a chosen minorant is at most its derivative bound times the sum of the two phase errors.

### 5a. `20 <= n <= 3t/10`

Use `P_4` on `I` and `s/4` on `O,P`. The nonoscillatory part is at least

\[
\frac{46}{25}\alpha t-(\alpha+1).
\tag{14}
\]

Indeed for `z<=3/25` it is `alpha(49/25-z)t`, minimized at `z=3/25`; thereafter it is `alpha(49/25-z)t+(z-3/25)t`, which increases.

For all harmonics `h<=4`, the common-bulk phase increment is at most

\[
8\bigl(\arccos(17/25)-\arccos(49/50)\bigr)<2\pi-6/5.
\]

Thus (10) bounds the common oscillatory loss by

\[
\frac{16}{3}S+\frac{2Wt}{n}\le\frac{16}{3}S+\frac{Wt}{10}.
\]

The coefficient of `t` is

\[
\frac{46}{25}\alpha-\frac W{10}
=\frac{2173-567\sqrt5}{750}>\frac65.
\tag{15}
\]

The bulk phase replacement costs `<8(27/20)=10.8`. Both outside windows lie in a negative bulk half after translating the second one, so their combined single-phase loss is `<6`. Their combined tail cost is `<.03` by (8), because `d_O+d_P<=9t/25`. Counting losses are `<1.71`; the common oscillatory constant is `<(16/3)(26/25)<5.55`. These constants sum to `<25`. Hence `Q_n(t)>=6t/5-25`.

The quoted elementary trigonometric bound can be checked using `arccos(.68)<.83`, `arccos(.98)>.2`, and `pi>3.14`: its left side is `<5.04<2pi-1.2`. Each arccos bound follows from the alternating cosine series at its displayed rational argument.

### 5b. `3t/10 <= n <= 17t/25`

Use `P_2` on `I` and `s/4` on `O,P`. The nonoscillatory part is at least

\[
\left(\frac{89}{75}+\frac z3\right)t-\frac53
\ge\frac{193}{150}t-\frac53.
\]

The common phase harmonics `h<=2` have upper increment below `2pi-2` because

\[
4\bigl(\arccos(3/10)-\arccos(49/50)\bigr)<2\pi-2.
\]

Use `arccos(.3)<1.27`, `arccos(.98)>.2`, and `pi>3.14` to check this. Formula (10), together with `n>=.3t`, bounds the common oscillatory loss by

\[
4\cdot\frac89+\frac{20}{3}\cdot\frac56=\frac{82}{9}.
\]

Phase replacement costs `<8`; outside single-phase oscillation costs `<6`; outside tails cost `<.081`. Including `5/3`, these losses sum to `<25`. This yields the asserted bound, since `193/150>6/5`.

### 5c. `n >= 17t/25`

Use only `s/4` on all three windows. Formula (13) gives `d_I+d_O+d_P>=12t/5`, so the nonoscillatory part is at least `6t/5-3/2`.

If `n<=t`, the common increments are below `pi`, and the split sum is at most `2+2t/n<5`. If `n>t`, the lower common increment is at least `2`, while the upper one is at most `2pi-4 arccos(a)<2pi-4/5`; (9), on two halves, gives a bound at most `9`. Thus the common contribution to the loss is at most `9/2`. The two outside sums cost at most `11` altogether by (11).

The integrated phase replacement over the three disjoint windows costs `<4`: each of the two bulk sequences is used at most once, with coefficient one half, and each total phase error is `<4`. The tail loss is at most `(49/25)t epsilon+epsilon<.281`. Total losses are `<22`, proving the result in this range.

## 6. Small positive even shifts `n <= 18`

Retain the centered window `m=n/2+s`, `s in Z`, `|s|<=47t/50`. Both arguments of the exact phase lie in `[-479t/500,479t/500]` because `n/2<=9` and `t>=500`.

Replace the exact relative phase first by `phi(s)=Psi_t(s+n/2)-Psi_t(s-n/2)`, then by

\[
\phi_0(s)=-2n\arccos(s/t).
\]

The first replacement, using (7) for each sequence and the derivative bound in (5), costs `<5(27/20)=6.75` in the sum of `P_4`.

For the second replacement, Taylor's formula gives

\[
|\phi(s)-\phi_0(s)|\le\frac{n^3}{24}
\sup_{|u-s|\le n/2}\frac{2|u|}{(t^2-u^2)^{3/2}}.
\]

Since `2u/(t^2-u^2)^{3/2}` increases for `u>=0`, summing this bound over the symmetric window gives

\[
\sum_s|\phi(s)-\phi_0(s)|
\le\frac{n^3}{24}\left(\frac{10}{t}+\frac{164}{t^2}\right)
\le\frac{2430}{t}+\frac{39852}{t^2}<5.02.
\tag{16}
\]

Here `a_1=479/500` satisfies `4((1-a_1^2)^(-1/2)-1)<10` and `4a_1/(1-a_1^2)^(3/2)<164`. Multiplying by the derivative bound `<27/20` makes this replacement cost `<6.78`.

For each harmonic `h<=4`, the phase `-2hn arccos(s/t)` on the positive half has monotone derivative bounded by

\[
\frac{2hn}{t\sqrt{1-(47/50)^2}}<.85.
\]

The sum-to-integral bound (12), reflected across zero, therefore gives error `<6` for each cosine sum. Including the constant term, the total sampling error for `P_4` is less than `alpha+6S<7`.

It remains to check

\[
I_n:=\int_{-47/50}^{47/50}P_4(-2n\arccos u)\,du>6/5.
\tag{17}
\]

For `n>=8`, use

\[
\left|\int_{-a_0}^{a_0}\cos(2hn\arccos u)\,du\right|
\le\frac{4hn}{4h^2n^2-1}
\]

to obtain

\[
I_n\ge\frac{47}{25}\alpha-
\frac{W}{n(1-1/(4n^2))}>1.211>6/5.
\]

For example, `alpha>1411/2000`, `W<457/500`, and `n>=8` suffice. For `n=2,4,6`, this is a finite exact algebraic check. With `a_0=47/50` and Chebyshev polynomials `T_j`, set

\[
M_q=\frac{T_{2q+1}(a_0)}{2q+1}-\frac{T_{2q-1}(a_0)}{2q-1}.
\]

Then `I_n=2a_0 alpha+sum_{h=1}^4 beta_h M_{hn}`. The recurrence `T_{j+1}(a_0)=2a_0T_j(a_0)-T_{j-1}(a_0)`, evaluated with rational arithmetic, and

\[
2236067977/10^9<\sqrt5<2236067978/10^9
\]

(verified by squaring) give the following rational enclosures:

| n | Lower bound for I_n | Upper bound for I_n |
|---|---:|---:|
| 2 | 1488510/10^6 | 1488511/10^6 |
| 4 | 1333198/10^6 | 1333199/10^6 |
| 6 | 1277502/10^6 | 1277503/10^6 |

Thus (17) holds in every needed small-shift case. The total replacement and sampling loss is `<6.75+6.78+7<21`, giving `Q_n(t)>=6t/5-21`.

Combining all cases proves `Q_n(t)>=6t/5-25`, and (2) proves the stated nonzero mixed-frequency bound.

## Reproduction of the three algebraic checks

The following code uses only rational arithmetic; the printed decimals are not used in the proof.

```python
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
```
