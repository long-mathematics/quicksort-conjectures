# Beta(2,2) right-tail continuation by a second-order convolution identity

## Status

All finite seed inequalities (S1)–(S4) below passed `positive_cert.py`, and (S0) is established by the scalar transform certificates. All analytic scalar inequalities passed the outward-rounded checker `check_right_wronskian_constants.py` at 180-bit precision. The high-frequency envelope (HF), including its finite seeds and both continuation ranges, has also been proved and certified in the companion high-frequency note and scripts. The integrated verifier finished with exit status zero; its transcript is `beta2_global_output.txt`. Thus the right-tail conclusion below is established. The 144 finite positive-tilt inversion checks through tilt 13 also passed. The companion `beta2_global_log_concavity.md` assembles the left, compact, finite-positive and eventual-positive ranges into a proof of global strict log-concavity. These are computer-assisted proof drafts awaiting independent mathematical review.

Let

\[
X\stackrel d=UX_1+(1-U)X_2+1-\beta H(U),
\quad U\sim\operatorname{Beta}(2,2),\quad\beta=12/7,
\]

with the centered solution. Write

\[
M(z)=\mathbb E e^{zX},\quad K(t)=\log M(t),\quad
P(z)=z^{1+\beta z},\quad F(z)=P(z)M(z),
\]

using the principal logarithm in the right half-plane. Set

\[
I(z)=(F*F)(z)=\frac{z^2e^{-z}}6F(z),\qquad
\lambda(t)=\frac{\sqrt{12}e^{t/2}}t,
\]

and

\[
d(z)=\log\left(\frac{z^{3+\beta z}e^{-z}}6\right),
\qquad l(t)=K'(t)+d'(t).
\]

Thus `I=e^d M`, `I'/I=l` on the positive real axis,

\[
d'(z)=3/z+\beta(\log z+1)-1,\quad
d''(t)=\beta/t-3/t^2,
\quad I''/I=l^2+l'.
\]

The target is strict log-concavity at every tilted mean `K'(t)`, `t≥13`.

## Finite inputs

The already established small-transform bounds used below are

\[
K(v)\le .09v^2\quad(0\le v\le1/4),
\qquad K(-v)\le .3v\log(1+v)\quad(v\ge0).
\tag{S0}
\]

The additional finite real checks are

\[
M(1)<1.2,\qquad
F'(v)\le4,\quad |F''(v)|\le12\quad(.1\le v\le1),
\tag{S1}
\]

and

\[
l(t)<1.05\lambda(t),\qquad K''(t)<.6\lambda(t)
\quad(1\le t\le13).
\tag{S2}
\]

For `z=t+iy`, define

\[
C(t,y)=M(t+iy)/M(t),\quad D(t,y)=\partial_tC(t,y),
\quad \sigma(t,y)=e^{iy/2}\frac{t}{t+iy},
\quad \delta(t,y)=d'(t+iy)-d'(t),
\]

and the Wronskian error

\[
E(t,y)=D(t,y)-l(t)(\sigma(t,y)-1)C(t,y)+\delta(t,y)C(t,y).
\]

Put `Y=7/4`, `q=√λ(t)y`, and

\[
H_0(q)=
\begin{cases}
e^{-.16q^2},&0\le q\le6,\\
e^{-5.76}(6/q)^6,&q\ge6.
\end{cases}
\]

The finite complex checks needed are

\[
|C(t,y)|\le H_0(q),\qquad
|D(t,y)|\le .6\lambda(t)yH_0(q)
\quad(12\le t\le13,\ 0\le y\le Y),
\tag{S3}
\]

and

\[
|E(13,y)|\le .04\lambda(13)yH_0(\sqrt{\lambda(13)}y)
\quad(0\le y\le Y).
\tag{S4}
\]

At zero frequency the ratios divided by `y` are interpreted by continuous extension. Strict margins should be certified there, using the corresponding transform derivatives.

The separately proved high-frequency input for the final inversion is

\[
|C(t,y)|\le .0005e^{-(t-7)}h(y),\quad
h(y)=(1+y^2/160)^{-5},
\quad t\ge13,\quad y\ge Y.
\tag{HF}
\]

## 1. Small positive arguments

From (S0), convexity and `K≥0`,

\[
0\le K'(v)\le K(2v)/v\le .36v\quad(0<v\le.1).
\]

Also `K''(v)<1` throughout this interval. One elementary bound is obtained from

\[
M''(v)\le
\frac{M(v+.15)+M(v-.15)-2M(v)}{.15^2}
\le
\frac{e^{.09(.25)^2}+e^{.3(.15)\log1.15}-2}{.15^2}<1,
\]

and `K''≤M''/M≤M''`.

Writing `a=βv log v+K(v)≤0`, direct differentiation gives

\[
F'(v)=e^a[1+\beta v(\log v+1)+vK'(v)]
\]

and

\[
F''(v)=e^a\left[
\beta(2\log v+3)+2K'(v)
+v(\beta(\log v+1)+K'(v))^2+vK''(v)
\right].
\]

For `L=−log v≥log10`, the positive terms in the last bracket are at most

\[
e^{-L}[1.72+\beta^2(L-1)^2]
\le .172+4\beta^2e^{-3}<.76,
\]

whereas `β(2L−3)>2.75`. Consequently,

\[
F''(v)<0,\qquad |F''(v)|\le\beta(-2\log v-3)
\quad(0<v\le.1).
\tag{1}
\]

We also use the explicit upper bound

\[
F'(v)\le
g(v):=1+\beta v(2\log v+1)+4.5v^2\log^2v.
\tag{2}
\]

To verify it, expand `e^a≤1+a+a²/2`, multiply by the positive bracket in `F'`, and use `K+vK'≤.45v²`. The coefficient of `v²log²v` is at most `1.5β²+.45/(log10)²<4.5`. The function `g` is positive for every positive `v`, since its quadratic part in `v log v` is bounded below by `1−β²/4.5>0`.

Finally, `F'>0` for all positive arguments: `K'≥0` and

\[
1/v+\beta(\log v+1)\ge\beta(2-\log\beta)>0.
\]

## 2. Real lower bound and small-child concentration

For `a=t/2`, the real convolution identity is

\[
1=\lambda(t)^2\int_0^aF(v)W_t(v)\,dv,
\qquad W_t(v)=F(t-v)/F(t).
\tag{3}
\]

For every `t≥12`,

\[
K'(t)>\lambda(t)-\beta t/2-3.
\tag{4}
\]

Here is a direct proof, without a continuation hypothesis. Put `w=logF`. Since `w''=K''+β/t−1/t²>0` on `[t/2,t]`, convexity gives `w(t−v)−w(t)≥−w'(t)v`. If (4) failed, then

\[
w'(t)\le\lambda-\beta\log\lambda+A_t,
\quad A_t=\beta(\log\sqrt{12}+1)-3+1/t.
\]

Use `F(v)≥v exp(βv logv)` and `exp x≥1+x` in (3), and set `r=λv`. The result is

\[
1\ge\int_0^{\lambda t/2}
r e^{-r}\left[1+\frac{\beta r\log r-A_tr}{\lambda}\right]dr.
\]

The full integral equals

\[
1+\frac{2\beta(3/2-\gamma)-2A_t}{\lambda}
>1+1.30/\lambda.
\]

The omitted gamma/logarithmic tail is less than `.1/λ` for `t≥12` (the lower limit is already greater than 698; this follows directly by `|log r|≤r` and the explicit incomplete gamma integrals). This is a contradiction.

Define

\[
D_0(t)=\beta t/2+3-\beta(\log t+1)-1/t
=\beta\log\lambda+3-\beta(1+\log\sqrt{12})-1/t.
\]

For `t≥13`, elementary differentiation shows

\[
D_0(t)\le .045\lambda(t),\qquad t\le\lambda(t).
\tag{5}
\]

For `0≤v≤1`, integrate the lower bound `w'(t-r)≥λ(t)e^{-r/2}−D_0(t)` to obtain

\[
W_t(v)\le\exp\{-2\lambda(1-e^{-v/2})+D_0(t)v\}.
\]

Consequently, with `r_t=.975λ−D_0(t)`,

\[
W_t(v)\le e^{-r_tv},\quad r_t\ge.93\lambda
\quad(0\le v\le.1),
\qquad
W_t(v)\le e^{-.74\lambda v}\quad(0\le v\le1).
\tag{6}
\]

The second bound uses `2(1−e^{-1/2})>.7869`. Since `w''>0` on `[1,∞)`, symmetry and convexity give

\[
F(v)W_t(v)\le F(1)e^{-.74\lambda}<1.2e^{-.74\lambda}
\quad(1\le v\le t/2).
\tag{7}
\]

For reference, under the tilted smaller-child law with density `λ²F(v)W_t(v)`, these estimates imply

\[
\Pr_t\{v>1\}\le .6t\lambda^2e^{-.74\lambda},
\qquad \mathbb E_t e^v\le1+2.6/\lambda.
\tag{8}
\]

For the latter, use `e^v≤1+ve^v`. The contribution to `E[ve^v]` from `v≤.1` is at most `2λ²/(r_t−1)^3<2.537/λ`. The contribution from `.1≤v≤1` is at most

\[
1.2\lambda^2\int_{.1}^\infty v^2e^{-(.74\lambda-1)v}\,dv<.002/\lambda,
\]

and the remainder is bounded by `.3t²λ² exp(t/2−.74λ)`, which is negligible. All inequalities improve as `λ≥λ(13)>177.23` increases.

## 3. Continuing the real upper bound

The finite upper bound in (S2) continues to every `t≥13`:

\[
.94\lambda(t)<l(t)<1.05\lambda(t).
\tag{9}
\]

The lower bound follows directly from (4). For the upper bound, argue at a first contact with `l=1.05λ`. All earlier arguments at least 1 satisfy the proposed bound. The identity `I''=F'*F'` gives

\[
\frac{I''(t)}{I(t)}
\le\lambda^2(1.05+1/\lambda)A_0(t),
\quad
A_0(t)=\lambda\int_0^{t/2}F'(v)W_t(v)\,dv.
\]

We claim `A_0<1.03`. On `(0,.1)` use (2) and (6), and extend the positive polynomial-logarithmic majorant to infinity. Writing `r=r_t`, the integral is at most

\[
\frac\lambda r+
\frac{\beta\lambda}{r^2}(3-2\gamma-2\log r)
+\frac{9\lambda}{r^3}\left[(3/2-\gamma-\log r)^2+\psi'(3)\right]
\le1/.975.
\tag{10}
\]

The last inequality is elementary. After subtracting `1/.975` and multiplying by `r²/λ`, bound `D_0r/(.975λ)≤D_0`, use `.93λ≤r≤λ`, and note that `(logλ−(3/2−γ))²/λ` decreases on this range. At `λ=λ(13)` the resulting upper bound is below `−5.2`, and it decreases thereafter. Here `ψ'(3)=π²/6−5/4`.

The contribution of `.1≤v≤1` to `A_0` is at most `(4/.74)e^{-.074λ}<.00002`. By (7) and the first-contact bound, the remaining contribution is at most `.6tλ(1.05λ+1)e^{-.74λ}`. Thus `A_0<1.03`. But `l'=K''+d''>0` at these tilts, whereas

\[
I''/I=l^2+l'>1.05^2\lambda^2
>\lambda^2(1.05+1/\lambda)1.03,
\]

a contradiction.

## 4. The exact Wronskian equation

Since `F(0)=0` and `F'(0)=1`, one has `I''=F'*F'`. Deform this convolution through `a=t/2` and `a+iy`, and integrate each real horizontal part once by parts. This yields

\[
I''(z)=2F(z)+2\int_0^aF''(v)F(z-v)\,dv
-2F'(a)F(z-a)+\int_a^{a+iy}F'(v)F'(z-v)\,dv.
\tag{11}
\]

The logarithmic singularity of `F''` at zero is integrable. Thus no nonintegrable endpoint derivatives occur.

Define

\[
P_z(v)=\frac{P(z-v)P(t)}{P(z)P(t-v)}.
\]

Direct differentiation of the Wronskian error gives the exact equation

\[
\partial_tE+[(1+\sigma)l+\delta]E
=[\sigma(\sigma-1)l'-\partial_t\sigma\,l]C+\mathcal R,
\tag{12}
\]

where

\[
\begin{aligned}
\mathcal R={}&\lambda(z)^2\int_0^aF''(v)W_t(v)
 [P_z(v)C(t-v,y)-C(t,y)]\,dv\\
&-\lambda(z)^2F'(a)W_t(a)
 [P_z(a)C(a,y)-C(t,y)]\\
&+\frac{\displaystyle\int_a^{a+iy}F'(v)F'(z-v)\,dv}
 {e^{d(z)}M(t)}.
\end{aligned}
\tag{13}
\]

This formula can be derived entirely in terms of `I,I',M,M'`; it does not require division by a possibly vanishing complex transform. Algebraically, where that division is legitimate, `E=C[l(z)−σl(t)]`.

## 5. Bounds for the commutator

We simultaneously continue the three inequalities in (S3)–(S4) to `t≥13`, `0≤y≤Y`. Under these bounds at previous tilts,

\[
K''(t)\le.6\lambda(t).
\tag{14}
\]

For `0≤v≤t/2`, one has `|P_z(v)|≤1`. Indeed the relevant real logarithmic derivative difference is

\[
\frac\beta2\log(1+(y/s)^2)
-\frac1s\frac{(y/s)^2}{1+(y/s)^2}\ge0
\quad(s\ge t/2).
\]

For `v≤1`,

\[
|P_z(v)-1|\le .15yv.
\]

Also `|d logH_0/d logq|≤11.52` and `(logλ)'<1/2`, so

\[
H_0(\sqrt{\lambda(t-v)}y)\le e^{2.88v}H_0(q).
\]

It follows that, for `v≤1`,

\[
|P_z(v)C(t-v,y)-C(t,y)|
\le vyH_0(q)e^{2.88v}(.6\lambda+.15).
\tag{15}
\]

The integral needed here satisfies

\[
A_1(t):=\lambda^2\int_0^1v|F''(v)|W_t(v)e^{2.88v}\,dv
\le4.15\log\lambda-8.
\tag{16}
\]

For `v≤.1`, combine (1) with `r_t−2.88≥.91λ`. Extending the logarithmic integral to infinity and correcting its exponentially small negative tail gives

\[
A_{1,\mathrm{small}}
\le \frac\beta{.91^2}
[2\log(.91\lambda)-5+2\gamma]+10^{-10}.
\]

For `.1≤v≤1`, use (S1), (6), and `.74λ−2.88≥.72λ`; the contribution is at most

\[
\frac{12}{.72^2}(1+.072\lambda)e^{-.072\lambda}<.001.
\]

The coefficient of `logλ` in the first bound is less than `4.141`, and its constant term is less than `−8.35`. This proves (16).

Every remainder term retains a factor `y`. For `v≥1`, use

\[
|D(r,y)|=|\operatorname{Cov}_r(X,e^{iyX})|
\le yK''(r)\le .6\lambda(t)y,
\]

and

\[
|P_z(v)-1|\le(2\beta/t+4/t^2)vy.
\]

By (7), `|F''(v)|W_t(v)≤2.4λ²e^{-.74λ}` on this portion; the bounds (9), (14) justify the derivative estimate. The endpoint is handled in the same way. The vertical integral in (13) has length `y`, and `|F'(a+ir)|≤2λ|P(a+ir)|M(a)` for `0≤r≤Y`. The latter follows from the real first absolute moment and the elementary logarithmic-derivative bound on `P`. Concavity of `Re(z logz)` gives the same exponential-power comparison as on the real segment; the remaining algebraic ratio costs at most `1+4Y²/t²`.

Since `H_0(q)≥5/λ³` on this frequency strip, and `t≤λ`, all `v≥1`, endpoint and vertical contributions together are bounded by

\[
.001\lambda yH_0(q).
\tag{17}
\]

Explicitly, after division by `λyH_0`, the integral over `v≥1`, endpoint term and vertical integral are bounded respectively by

\[
.037\lambda^9e^{-.74\lambda},\qquad
.077\lambda^7e^{-.74\lambda},\qquad
.516\lambda^6e^{-.74\lambda}.
\]

For the first bound use `|F''|W≤2.4λ²e^{-.74λ}`, the commutator bound `.602λvy`, integrate `v` to `t/2`, and then use `t≤λ` and `H_0≥5/λ³`. For the endpoint use `F'(a)W(a)≤1.272λe^{-.74λ}`. For the vertical term the algebraic-power ratio is at most `1+4Y²/t²<1.073`; the two derivative factors each cost at most `2λ`. The sum is less than `.001` at `λ(13)` and decreases thereafter. This estimate also covers `y↓0`, because the factor `y` was retained before division.

## 6. Closing the Wronskian and Fourier bounds

On `t≥13`, `y≤Y`,

\[
\Re[(1+\sigma)l+\delta]\ge1.53\lambda.
\tag{18}
\]

Indeed `Reδ≥0`, while

\[
\Re\sigma\ge\frac{\cos(Y/2)}{1+(Y/13)^2}
\]

and (9) applies. Further, `|σ|≤1`, `|σ−1|≤y/2`, `|∂tσ|≤y/t²`, and `l'≤.6λ+β/t`. Therefore the first forcing term in (12) is bounded by `.307λ yH_0(q)`.

Combining (15)–(17), the total forcing in (12), divided by `λyH_0(q)`, is at most

\[
(.6+.15/\lambda)(4.15\log\lambda-8)+.308
<.04(1.53\lambda-2.4).
\tag{19}
\]

At `λ=λ(13)` the two sides are respectively less than `8.412` and greater than `10.751`. The derivative of the left side with respect to `λ` is at most `2.49/λ`, whereas that of the right side is `.0612`. Thus the difference increases thereafter.

For fixed `y`, the logarithmic derivative in `t` of `λyH_0(√λy)` is at least `−2.4` (use the one-sided derivatives at the join). Equations (18)–(19) therefore exclude a first contact with the bound `|E|=.04λyH_0`.

Returning to the definition of `E`,

\[
D=l(\sigma-1)C+E-\delta C,
\qquad |\delta|\le(\beta/t+3/t^2)y.
\]

Consequently `|D|<.566λyH_0<.6λyH_0`, excluding a derivative-bound contact.

For `G=e^{-iyK'(t)}C`, one has `∂yG=i e^{-iyK'(t)}D`. Direct elementary bounds on `σ` give

\[
l\Im\sigma\ge
\begin{cases}
.393\lambda y,&q\le6,\\
.333\lambda y,&0\le y\le Y.
\end{cases}
\]

Thus, at a putative modulus contact `|G|=H_0`, its outward derivative is at most `−.352λyH_0` in the Gaussian range and `−.292λyH_0` afterward. These are strictly below the envelope derivatives, respectively `−.32λyH_0` and `−6λyH_0/q²` (the latter coefficient is at most `1/6`). A first contact in `t` is therefore impossible, since at that tilt the modulus cannot touch the envelope from below as a function of `y`. At zero frequency use the continuous ratios: from `E/y→i[l'−(.5−1/t)l]`, the variance has a strict lower bound exceeding `.32λ` and an upper bound below `.6λ`. These strict margins start the continuation there as well.

This establishes all three bootstrap inequalities for every `t≥13` on the stated frequency strip.

## 7. Positivity of the inversion integral

It is enough to show

\[
\Re\int_0^\infty q^2G(t,q)\,dq>0,
\]

because this makes the centered tilted density's second derivative at zero strictly negative. Undoing the fixed tilt preserves the sign of logarithmic curvature.

Let `G_*` solve

\[
\frac{dG_*}{dq}=\frac{i l(t)}{\sqrt\lambda}(\sigma-1)G_*,\qquad G_*(0)=1.
\]

For `q≤6`,

\[
e^{-.2625q^2}\le|G_*|\le e^{-.1965q^2},\qquad
|\arg G_*|\le\frac{1.05q^3}{24\sqrt\lambda}.
\]

The phase bound follows from `1−Reσ≤y²/8`; `σ` is the characteristic function of `1/2−E/t` with `E` standard exponential. Variation of constants and the total error `.041λyH_0` give

\[
|G-G_*|\le
\frac{.041}{2(.1965-.16)}
(e^{-.16q^2}-e^{-.1965q^2}).
\]

At the worst tilt `t=13`, the central positive integral is at least

\[
\int_0^6q^2e^{-.2625q^2}dq>3.29379.
\]

The phase loss is at most

\[
\frac{1.05^2}{1152\lambda(13)}
\int_0^\infty q^8e^{-.1965q^2}dq<.04752.
\]

The integrated differential-equation error is below `1.03149`. The power part of `H_0` costs at most

\[
\int_6^\infty q^2e^{-5.76}(6/q)^6dq
=72e^{-5.76}<.22689.
\]

Finally (HF) costs at most

\[
\lambda(t)^{3/2}(.0005)e^{-(t-7)}
\int_0^\infty y^2(1+y^2/160)^{-5}dy<.36317.
\]

This decreases with `t`; the beta integral is less than `124.183`. The total remaining margin is greater than

\[
3.29379-.04752-1.03149-.22689-.36317>1.6247.
\]

Thus the right-tail log curvature is strictly negative at every `K'(t)`, `t≥13`; the finite seed and high-frequency certificates required above have all passed.

## High-frequency overlap at the boundary

The low-frequency envelope is compatible with (HF) at `y=7/4`: at `t=13`,

\[
H_0(\sqrt{\lambda(13)}\,7/4)<9.194\cdot10^{-7},
\]

whereas the right side of (HF) exceeds `1.1272·10^{-6}`. Their ratio is a constant times `t^3e^{-t/2}`, whose logarithmic derivative `3/t−1/2` is negative. The scalar moment bound (8) supplies the required horizontal contraction in the separate high-frequency proof.

## Monotonicity reductions in the scalar checker

The companion script checks endpoint arithmetic with outward rounding; the unbounded ranges reduce to those endpoints as follows.

- `λ` increases and `t/λ` decreases for `t≥13`. The ratio `D_0/λ` decreases because `D_0'≤β/2` while `D_0(λ'/λ)≥D_0(13)(1/2−1/13)>β/2`. The same argument applies to the lower-bound deficit `D_0+1−2/t` for `l`, using derivative upper bound `β/2+3/13²`.
- In (10), the reduced upper bound is the sum of a negative multiple of `logλ`, a constant, and `9[(logλ−ψ(3))²+ψ'(3)]/(.93λ)`. The final term decreases because `logλ−ψ(3)>2` on this range.
- Every discarded gamma tail is an explicitly displayed polynomial times an exponentially decreasing function. The expressions used in the checker decrease beyond their displayed lower endpoint; for instance `(1+.072λ)e^{-.072λ}` decreases for positive `λ`, and `λ^j e^{-.74λ}` decreases for every `j≤9` once `λ≥λ(13)>9/.74`.
- The middle contribution to `λ E_t[ve^v]` is a sum of positive multiples of `λ³(.74λ−1)^{-j}e^{-.074λ}`, `j=1,2,3`; its logarithmic derivative is at most `3/λ−.074<0`.
- The strict forcing comparison (19) uses the derivative comparison stated immediately after it. The central damping lower bound increases with `t`, since `1/t` and `1/λ` decrease. The whole-strip damping and all algebraic error bounds improve for the same reason.
- The high-frequency inversion cost has logarithmic derivative `(3/2)(1/2−1/t)−1<0`. The phase loss is proportional to `1/λ`. All remaining inversion-budget terms are constants.
