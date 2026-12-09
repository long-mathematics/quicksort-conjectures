---
title: "Global Strict Log-Concavity for Median-of-Three Quicksort"
date: "8 December 2026"
---

This research draft assembles the global theorem, the analytic tail arguments, and the descriptions of every finite arithmetic certificate. The complete integrated verifier passed on 8 December 2026. The companion archive contains the source code, generated interval data, and successful transcript. The analytic arguments are proof drafts for independent review; the arithmetic is certified with outward Arb/Acb intervals.

The fixed point and normalization are stated in Part I. Part VI reproduces the earlier compact argument from repository commit `2353e8a6e41417c44eef77fc1f7422348e9d5c78`; its statement about unresolved far-tail maxima describes the earlier result, before the present tail extensions. Equation labels are local to each part.

\clearpage

# I. Global theorem and coverage


**Computer-assisted research theorem, 8 December 2026.** All individual finite
certificates described below have passed. The integrated run is recorded in
`beta2_global_output.txt`. The proof arguments and arithmetic certificates have
been internally checked; they remain appropriate subjects for independent
mathematical review.

Let \(U\sim\operatorname{Beta}(2,2)\),
\(H(u)=-u\log u-(1-u)\log(1-u)\), and let \(X\) be the centered
finite-variance solution of

\[
 X\overset d=UX_1+(1-U)X_2+1-\frac{12}{7}H(U),
\]

with independent copies independent of \(U\). This is the symmetric
Beta(2,2), or median-of-three, entropy fixed point in the normalization used
by the existing compact theorem. Write \(f\) for its positive smooth density,
\(M(t)=\mathbb E e^{tX}\), and \(\mu(t)=(\log M)'(t)\).

### Theorem

The logarithm of the density has strictly negative second derivative
everywhere:

\[
 \boxed{\quad (\log f)''(x)<0\qquad\text{for every }x\in\mathbb R.\quad}
\]

Consequently the density is strictly log-concave and has a unique mode. The
existing certified mode enclosure therefore identifies its only critical
point:

\[
 -0.1525920397372382794<m<-0.1525920397372382792.
\]

The new assertion is global strict log-concavity. The third-log-derivative
claim in the original compact certificate retains its original compact
domain; no global higher-derivative assertion is made here.

### Four overlapping pieces of the proof

The proof uses one fixed exponential tilt when differentiating the density
at each point. Its four pieces are:

| Piece | Certified range of \(x\) | Proof and finite inputs |
|---|---|---|
| Negative-tilt stopped tree | \(x\le\mu(-128)\) | `beta2_left_tail.md`, `run_beta2_left.py` |
| Original compact inversion | \([-5/4,87/8]\) | `notes/beta2.md`, `check_beta2_compact.py` |
| Positive fixed-tilt inversion | \([\mu(7),\mu(13)]\) | `beta2_positive_finite.md`, `run_beta2_positive.py` |
| Positive-tilt Wronskian continuation | \(x\ge\mu(13)\) | `beta2_right_tail_wronskian.md`, its scalar checker, and the high-frequency argument |

The exact overlap checks give

\[
\begin{aligned}
 \mu(-128)&=-1.1236489248784597663829491313367181066\ldots>-1.25,\\
 \mu(7)&=8.6733617284443566285879042813783572240\ldots<10.875,\\
 \mu(13)&=164.40527231236190658922881657283773954\ldots.
\end{aligned}
\]

There is therefore no gap between the analytic tails and the two finite
inversion intervals. The latter positive interval ends at the exact same
tilted mean at which the right-tail continuation begins. Their union is
the whole real line.

#### Negative tilts

For \(A(s)=sM(-s)s^{-(12/7)s}\), the exact auxiliary identity is
\(s^2A(s)=6e^{-s}(A*A)(s)\). The extra factor of \(s\) compared with
ordinary Quicksort changes both the logarithmic curvature and the
Brascamp--Lieb correction. The finite assertions imply the global variance
bound

\[
 s(\log M)''(-s)<.29-1.15/s\qquad(s>128).
\]

Stopping the tilted split tree at mass 128, retaining leaves of masses
32 through 128, and controlling the small leaves gives a strictly positive
Fourier inversion test. The certified positive margin is greater than
1.4893 in its normalized frequency coordinates. Ninety-four real strips
supply all finite variance, characteristic-function modulus, and phase
inputs; a separate scalar ratio certificate controls all omitted
frequencies. This closes the entire left tail, including the interval
previously outside the compact computation.

#### Positive tilts

Here the useful convolution is

\[
 F(z)=z^{1+(12/7)z}M(z),\qquad
 I(z)=(F*F)(z)=\frac{z^2e^{-z}}6F(z).
\]

The identity \(I''=F'*F'\) leads to a stable Wronskian equation. It is the
second-order counterpart of the ordinary Quicksort contour calculation.
Finite seeds at tilts 12 through 13, including an explicit residual bound
at tilt 13, continue to every larger tilt. Gaussian comparison on the low
frequencies and a power-six envelope on the intermediate frequencies make
the second derivative of the centered tilted density strictly negative.

The high frequencies are handled separately by the exact deformed-contour
identity. Scalar kernel bounds first continue the base envelope
\(h(y)=(1+y^2/160)^{-5}\). Four bounded majorant iterations supply the
high-frequency seed above frequency 25 for tilts 7 through 8; sixteen
additional transform strips cover frequencies 3.5 through 25 there.
Positive real upper sums then continue

\[
 |C(t,y)|\le .0005e^{7-t}h(y)
\]

through tilt 13, and the analytic smaller-child estimates continue it for
all later tilts above frequency \(7/4\). The same envelope supplies the
omitted tails in 144 fixed-tilt inversion tests joining the original compact
interval to \(\mu(13)\). Their smallest displayed positive margin exceeds
0.0017445.

### Verification and reproduction

Use Python 3 on Linux, `python-flint==0.9.0`, and assertions enabled. Keep the
two directories `beta2_work` and `beta2_right_work` together. From
`beta2_work`, run

```bash
python3 -u run_beta2_global.py
```

The driver checks the left-tail inputs, reruns the original compact verifier,
checks every positive finite seed and inversion inequality, and invokes the
Wronskian and high-frequency scalar verifiers. No plot, floating-point fit,
tail asymptotic, or unproved numerical cutoff is used in place of a strict
interval comparison.

The pickle files are generated interval data. Including the 2,500-moment
cache avoids the roughly 29-minute initial moment calculation; deleting the
generated pickle files causes the drivers to regenerate them. All disk,
interpolation and Fourier errors are retained as interval radii. The
arithmetic checks certify the numerical statements in the analytic proof;
they are not a formal proof-assistant verification of the analytic arguments.

The separate high-frequency proof and its scripts are in `../beta2_right_work`.
The original Beta(2,2) compact verifier has been included without changes
as `check_beta2_compact.py`; the adjustable-precision moment recurrence used
by the new work is the local `scripts/check_beta2.py`.


\clearpage

# II. The entire left tail


Computer-assisted research proof, 8 December 2026. All 94 finite transform
rectangles and every scalar comparison below passed with outward interval
arithmetic; see `beta2_left_output.txt`. The original compact certificate was
independently rerun successfully; see `compact_certificate.log`. The analytic
arguments still warrant independent mathematical review. No asymptotic
equivalent is used to replace any finite inequality.

### Statement and notation

Let

\[
 X\overset d=UX_1+(1-U)X_2+1-\beta H(U),\qquad
 U\sim\operatorname{Beta}(2,2),\quad \beta=12/7,
\]

where the solution is centered and has finite variance, and
\(H(u)=-u\log u-(1-u)\log(1-u)\). Write
\(M(z)=\mathbb E e^{zX}\), \(K=\log M\) on the real axis,
\(k(s)=K(-s)\), \(V(s)=k''(s)\), and \(\mu(t)=K'(t)\).

**Theorem.** The density satisfies
\((\log f)''(x)<0\) for every \(x\le\mu(-128)\), and
\[
 \mu(-128)=-1.1236489248784597663829491313367181066\ldots>-5/4.
\]
Combined with the existing compact certificate this gives
strict negative logarithmic curvature on \(( -\infty,87/8]\).

The analytic inputs concerning existence, full support and exponential moments
are those already used in the repository's Beta(2,2) compact theorem. The new
argument is the quantitative negative-tilt part of the ordinary Quicksort
shape proof, with all constants and the auxiliary convolution corrected for
the Beta(2,2) law.

For any fixed real tilt \(t\), put

\[
 C(t,y)=M(t+iy)/M(t),\qquad
 I(t,x)=\int_0^\infty y^2\Re\{e^{-ixy}C(t,y)\}\,dy.
\]

Absolute convergence and \(I(t,x)>0\) imply strict negative log curvature at
\(x\): the tilted density \(p_t=e^{tx-K(t)}f\) has
\(p_t''(x)=-I(t,x)/\pi<0\), and
\((\log f)''=(\log p_t)''\le p_t''/p_t<0\). The tilt is held fixed in these
derivatives.

### 1. Bounds for constructing the transform disks

The following comparisons are proved by induction for the finite tree sums
and then by Fatou, or by a first-contact argument where indicated:

\[
\begin{aligned}
 k(s)&\le .3s\log(1+s) &&(s\ge0),\\
 k(s)&\le .28s\log s-.3s &&(s\ge8),\\
 k(s)&\le .273s\log s-.36s &&(s\ge16),\\
 K(4)&<1.798,\quad K(6)<7.175,\quad K(8)<25.364.
\end{aligned}
\tag{1}
\]

Here and below every terminating decimal is a rational constant.

For the first bound set \(B(s)=.3s\log(1+s)\) and

\[
 W(s,u)=s(\beta H(u)-1)+B(su)+B(s(1-u))-B(s).
\]

The function \(W\) increases on \([0,1/2]\), because
\(B''(r)\le .6/r\) and \(\beta>.6\). The exact second toll moment is
\(\mathbb E(1-\beta H)^2=97/49-48\pi^2/245<.05\).
For \(s\le1/8\), Taylor's bound gives \(\mathbb E e^W<1\): its negative
mean is at least \(2(.3)s^2/[5(1+1/8)^2]\), whereas its quadratic remainder
is at most

\[
 \tfrac12e^{(\beta\log2-1)/8}
 \bigl(.1+2(.3)^2/64\bigr)s^2.
\]

For \(s\ge16\), writing
\(D_s=\log(1+s)-u\log(1+su)-(1-u)\log(1+s(1-u))\), Jensen gives
\(H-D_s\le\log((s+2)/(s+1))\le1/(s+1)\). Thus
\(W\le s[(\beta-.3)\log2-1+.3/(s+1)]<0\).
`negative_bound.py` covers \([1/8,16]\) by 69 adaptively bisected
intervals, with outward Arb arithmetic and upper sums on 1,024 equal cells
of \([0,1/2]\). Exact beta CDF increments are the integration weights.

For the positive bounds first use \(K(t)\le .09t^2\) on \([0,1/4]\).
The same second-order argument applies; `positive_bound.py` checks its scalar
margin using \(\mathbb E U^2(1-U)^2=3/70\). Then bound \(K\) at mesh points
of spacing \(1/64\) by convex chords. At a candidate value of \(K(ih)\),
the normalized logarithm of the recursion's integrand is bounded by the
piecewise linear interpolation of

\[
 K(jh)+K((i-j)h)-K(ih)
 +ih+\beta\{jh\log(jh)+(i-j)h\log((i-j)h)-ih\log(ih)\}.
\]

The entropy contribution here is convex. The exponential of each chord is
integrated exactly against the quadratic beta density. Increasing the
candidate \(K(ih)\) decreases this normalized bound away from the endpoints,
so a strict integral bound below one excludes any larger true value.

The second bound in (1) is checked on \([8,32]\) using transform evaluations
from the initial disk below. At a hypothetical later contact, if both children
are at least 8 the exponent is at most
\(s[(\beta-.28)H-1]<0\). Otherwise the smaller child has mass below 8,
the entropy is at most \(H(1/4)\) for \(s\ge32\), and its excess over the
candidate bound is below
\(.3+.02\cdot8\log8+.3\cdot8<3.1\). Therefore the total exponent is
negative. `negative_sharp.py` checks all these bounds. Likewise
`negative_sharper.py` checks the third bound on \([16,64]\), and for
\(s\ge64\) uses the exceptional-child allowance
\(.3+.027\cdot16\log16+.36\cdot16\), which is smaller than the entropy
saving.

#### Certified analytic continuation

If a disk has real diameter \([-L,R]\), put

\[
 a=\frac{2LR}{L+R},\qquad p=\frac{L-R}{L+R},\qquad
 z=\frac{aw}{1+pw}.
\]

Convexity of \(K(t)+dt\), together with (1), proves the following disk bounds:

| Purpose | \(R\) | \(L\) | \(d\) | \(\log\sup|e^{dz}M(z)|\) below |
|---|---:|---:|---:|---:|
| Initial finite comparison | 4 | 240 | 1.5 | 38 |
| Improved finite comparison | 8 | 512 | 1.375 | 37 |
| Negative-tilt Fourier grid | 8 | 512 | 1.28 | 36 |
| Far-left Fourier grid | 8 | 1024 | 1.5 | 38 |
| Low-tilt Fourier grid | 8 | 2048 | 1.72 | 40 |

The original Beta(2,2) gamma recurrence computes Taylor coefficients of \(M\)
with interval arithmetic, at degrees 1,000 and 2,500 respectively. The
coefficient precision is 10,000 and 22,000 bits. If
\(c_j=[z^j]e^{dz}M(z)\), the disk coefficients are

\[
 a_n=\sum_{j=1}^n c_j a^j {n-1\choose j-1}(-p)^{n-j}.
\]

They are formed by one polynomial convolution. A degree-\(N\) disk series
has tail bounded by \(e^B|w|^{N+1}/(1-|w|)\), with \(B\) from the last
column. Differentiated tails are obtained by differentiating this positive
power series. `disk.py` retains every coefficient and truncation error as an
Arb/Acb ball.

### 2. The finite transform assertions

The real-axis assertions are

\[
\begin{aligned}
 sV(s)&<.29 &&(0<s\le128),\\
 sV(s)&>.256 &&(32\le s\le128),\\
 sV(s)&<.29-1.2/s &&(40\le s\le128).
\end{aligned}
\tag{2}
\]

The Fourier assertions use
\(h_s(y)=(1+y^2/(160+40s))^{-5}\):

\[
 |C(-s,y)|\le h_s(y)\quad(0\le s\le128,\ 0\le y\le52).
\tag{3}
\]

For \(32\le r\le128\), \(0\le b\le.8\), put
\(L_r(b)=e^{-ibr\mu(-r)}C(-r,br)\). The assertions are

\[
 e^{-.14b^2r}\le |L_r(b)|\le e^{-.115b^2r},\qquad
 |\arg L_r(b)|\le .05b^3r.
\tag{4}
\]

`left_grid.py` encloses transform values at vertical meshes, using real
strips of widths 1, 4, 2, 1, 1/2 and 1/4 on the respective tilt ranges
\([-128,-120],[-120,-64],[-64,-32],[-32,-16],[-16,-4],[-4,0]\).
There are 94 real strips. Each local interpolant has degree 16 at the nodes
\(i j/8\), \(-8\le j\le8\), after centering the transform by a finite
dyadic approximation to its tilted mean. The same analytic remainder as in
the ordinary Quicksort verifier is used. If the centered transform is bounded
by \(A\) on the radius-five circle, its interpolation error on \(|w|\le R\)
is at most

\[
 \frac{AR}{5-R}\prod_{j=1}^{8}
 \frac{R^2+(j/8)^2}{25-(j/8)^2}.
\]

The radius-five bound follows from the two real transform values at the
strip center plus or minus five strip widths. Radius .711 covers each
complex rectangle, and radius .9 with Cauchy circles of radius .18 controls
the first three derivative errors. `left_cert.py` adaptively subdivides the
rectangles to prove (2)--(4). At frequency zero it uses logarithmic second
and third derivatives, avoiding division by vanishing powers of frequency.
Every uncertain quantity remains an interval; the certificate succeeds only
through strict interval comparisons.

### 3. Brascamp--Lieb continuation of the variance

Define

\[
 A(s)=sM(-s)s^{-\beta s},\qquad B=-\log A.
\]

The exact auxiliary convolution and curvature identities are

\[
 s^2 A(s)=6e^{-s}(A*A)(s),\qquad
 B''(s)=\beta/s+1/s^2-V(s).
\]

For \(R\) with density proportional to \(A(r)A(s-r)\), Brascamp--Lieb
gives

\[
 B''(s)\ge
 \mathbb E\frac{B''(R)B''(s-R)}{B''(R)+B''(s-R)}-\frac2{s^2}.
\tag{5}
\]

At zero \(B'\) is singular, so one must not write an unregularized
infinity-minus-infinity variance identity. Apply the usual one-dimensional
Brascamp--Lieb argument to \(B_\varepsilon(r)=B(r)+\varepsilon/r\) first.
Its density vanishes sufficiently fast at the endpoints. The convolution
and its first two derivatives converge as \(\varepsilon\downarrow0\):
split the convolution at \(s/2\), so differentiation under the integral
acts on the factor bounded away from zero. Fatou gives (5). The same
regularization also preserves every lower bound on \(B''\) used below.

We claim \(sV(s)<.29-1.15/s\) for all \(s>128\). At a first contact put
\(c=\beta-.29=997/700\). The finite seeds and induction imply

\[
 B''(r)\ge c/r,\qquad
 B''(r)\ge c/(r-1.48)\quad(r\ge40).
\]

Indeed the finite stronger bound supplies
\(2.2/(c+2.2/40)>1.48\), and the inductive bound above 128 supplies
\(2.15/(c+2.15/128)>1.49\). The posterior potential has second derivative
at least \(4c/s\), is symmetric about \(s/2\), and therefore
\(|R-s/2|\) is stochastically dominated by
\(|N(0,s/(4c))|\). This follows directly by a decreasing density ratio
on the positive half-axis.

For all \(s\ge128\), normal tail bounds give
\(\Pr(\min(R,s-R)<40)<10^{-6}\). On the complementary event the harmonic
curvature in (5) is at least \(c/(s-2\cdot1.48)\), and everywhere it is
at least \(c/s\). Hence

\[
 B''(s)\ge\frac cs+
 \frac{2c\cdot1.48(1-10^{-6})-2}{s^2}
 >\frac cs+\frac{2.15}{s^2},
\]

contradicting contact. This proves the global variance bound and Gaussian
posterior domination. An independent audit is in `bl_continuation_audit.md`.

### 4. All omitted negative-tilt frequencies

The envelope (3) continues to every \(y\ge0\) for \(s\le128\), and to
\(y\ge.8s\) for \(s>128\). Write
\(X=y^2/(160+40s)\), \(r=160/(160+40s)\), \(v=1-u\). The product of
child envelopes divided by the parent envelope is

\[
 P(X,r,u)=\left[
 \frac{1+X}{(1+Xu^2/(u+rv))(1+Xv^2/(v+ru))}
 \right]^5.
\]

Every newly claimed point has \(X\ge.3\) and
\(r\le\min(1,X/16)\). `left_ratio.py` proves
\(\int_0^1P(X,r,u)\,du<1\) throughout that region by upper sums and
adaptive interval subdivision. The tail \(X\ge128\) has a direct decreasing
majorant. This check terminates with 13 bounded parameter rectangles.

The sign of \(P-1\) is positive near the endpoints and negative in the
middle, with the unique crossing given by \(r(1+r)=Xuv\). The posterior
split density increases toward the middle because \(B\) is convex.
Consequently its integral of \(P\) is also below one. First contact along
each ray \((s,y)\mapsto(\lambda s,\lambda y)\) proves the asserted
continuation, using the fixed-point equation and its two child points on
the same ray.

### 5. Stopped-tree inversion

Start with mass \(s>128\) and split by the posterior law, stopping when a
mass is at most 128. The tree is almost surely finite: the posterior is more
central than uniform, so the expected sum of squared active masses after
\(n\) levels is at most \(s^2(2/3)^n\). Call leaves in \([32,128]\)
good, and let \(B_0\) be the total mass of the smaller leaves.

The normal posterior bound gives
\(\Pr(\min(R,s-R)<32)<2\cdot10^{-11}\) at every split. Induction gives

\[
 \mathbb E e^{.08 B_0}\le e^{10^{-11}(s-64)}.
\tag{6}
\]

On the good splitting event the proposed exponential bound gains at least
\(32\cdot10^{-11}\) in the exponent; on the exceptional event the ratio
is at most \(e^{.08\cdot32}\). The required scalar inequality is
\(e^{-32\cdot10^{-11}}+2\cdot10^{-11}e^{2.56}<1\).
Truncation followed by Fatou justifies the induction on the random tree.

Condition on the tree and on the draws in its small leaves. If \(M_0\)
is the resulting conditional mean of \(s(X-\mu(-s))\), total variance,
(2), (5), and (6) yield

\[
 \mathbb E M_0^2\le .29s-.256(s-\mathbb E B_0)<.0341s.
\]

Put \(y=bs\), \(q=b\sqrt s\). By (4), the conditional characteristic
function has modulus at least \(e^{-.14q^2}\), modulus at most
\(e^{-.115q^2}e^{.115b^2B_0}\), and argument
\(bM_0+\theta\) with \(|\theta|\le .05q^3/\sqrt s\). Use
\(1-\cos w\le w^2/2\) on the part up to \(e^{-.115q^2}\), and the
bound 2 on the excess. For \(0\le q\le.8\sqrt s\), the real part after
averaging is at least

\[
 e^{-.14q^2}
 -\frac12 e^{-.115q^2}
   \left(\sqrt{.0341}\,q+\frac{.05q^3}{\sqrt{128}}\right)^2
 -2e^{-.115q^2}(e^{2\cdot10^{-11}q^2}-1).
\tag{7}
\]

Integrate (7) against \(q^2\,dq\). `left_constants.py` verifies the
following outward bounds using elementary Gaussian integrals:

| Contribution | Value, shown for inspection |
|---|---:|
| Positive Gaussian integral up to \(.8\sqrt{128}\) | 8.4587233235 |
| Phase loss, extended to infinity | 6.1138010030 |
| Bad-leaf loss, extended to infinity | less than \(6\cdot10^{-9}\) |
| Omitted high frequencies | less than .8556017894 |
| Remaining positive margin | greater than 1.4893 |

For the last row of losses use the envelope from Section 4. In the
\(q\) variable it is
\((1+q^2/(40+160/s))^{-5}\). Its tail decreases with \(s\), including
the increasing lower limit \(.8\sqrt s\), so evaluate at 128. A tangent
power bound in \(\log q\), with exponent
\(10X/(1+X)>3\) at the cutoff, bounds the integral explicitly.

Thus \(I(-s,\mu(-s))>0\) for every \(s\ge128\). Since \(\mu\)
increases and maps the real line onto itself, this proves the left-half-line
statement. `left_overlap.py` enclosed \(\mu(-128)\) with radius less than
\(4.58\cdot10^{-56}\) and proved the strict overlap with \(-5/4\).

### Reproduction

Python 3 with `python-flint==0.9.0` and assertions enabled is required.
`run_beta2_left.py` regenerates all intervals and runs every comparison.
The moments and transform grids are derived data; deleting their pickle
files forces regeneration. The original compact certificate remains a
separate dependency for extending the left-half-line result through
\(87/8\). This work makes no claim about \(x>87/8\).

The completed cached-data run took 52.76 seconds. The first generation of
2,500 moment coefficients at 22,000-bit precision took 1,756.8 seconds.


\clearpage

# III. Finite positive-tilt certificates


All assertions in this note passed with outward Arb/Acb arithmetic on
8 December 2026. These are the finite inputs to the high-frequency and
Wronskian continuation arguments, rather than a substitute for those analytic
arguments. The recorded output is `beta2_positive_output.txt`.

Write \(M(z)=\mathbb E e^{zX}\), \(K=\log M\) on the real line,
\(\beta=12/7\), and

\[
 C(t,y)=M(t+iy)/M(t),\quad D(t,y)=\partial_t C(t,y),\quad
 h(y)=(1+y^2/160)^{-5},\quad d_0(t)=.0005e^{7-t}.
\]

All terminating decimals below denote rational numbers. The finite routines
use the same interval moment recurrence and analytic disk continuation as the
left-tail proof. `run_beta2_positive.py` runs every check in this note.

### 1. Two positive transform disks

The positive comparison verifier gives

\[
 K(1)<.07324,\qquad K(9)<45.140,\qquad K(14)<555.763.
\]

In particular \(M(1)<1.2\). The sharper negative comparison from the
left-tail proof gives
\(K(-s)\le .273s\log s-.36s\) for \(s\ge16\). Convexity then proves
the following bounds on the disks with the indicated real diameters:

| Real diameter | Function | Absolute bound |
|---|---|---|
| \([-8192,9]\) | \(e^{2.1z}M(z)\) | \(e^{64.05}\) |
| \([-512,14]\) | \(e^{.25z}M(z)\) | \(e^{560}\) |

`right_disk_bounds.py` checks the endpoint inequalities. The 2,500 exact
interval Taylor coefficients are transformed to disk coefficients by the
Möbius substitution described in `beta2_left_tail.md`. The remainder is the
geometric Cauchy bound for that disk. The first disk is used for the finite
strips below 7 and for the extended high-frequency seed on \([7,8]\); the
second is used on \([7,13]\).

The disk polynomial is evaluated using Arb's real-polynomial/complex-argument
routine, with outward rounding of the input coefficients. Generic complex
Horner evaluation causes severe interval wrapping at some of these points;
the stable evaluator retains the same mathematically valid enclosures while
avoiding that loss of precision. No interval uncertainty is discarded.

### 2. Common interpolation and its remainder

`positive_grid.py` generates 204 real strips. The widths are \(1/4\) on
\([0,3]\), \(1/8\) on \([3,5]\), \(1/16\) on \([5,10]\), and
\(1/32\) on \([10,13]\). Each strip has center \(t_0\) and width \(h\).
A finite dyadic number \(m_0\), obtained from a rigorous derivative enclosure,
centers the phase; its exact value is immaterial to the validity of the
construction.

For each frequency center \(jh\), interpolate

\[
 U_j(w)=\frac{e^{-m_0h(w+ij)}M(t_0+h(w+ij))}{M(t_0)}
\]

at \(w=ik/8\), \(-8\le k\le8\), by a polynomial of degree at most 16.
The denominator is a strictly positive real interval. An upper bound on the
radius-five circle is supplied by

\[
 A=\frac{M(t_0-5h)e^{5m_0h}+M(t_0+5h)e^{-5m_0h}}{M(t_0)}<10.
\]

This is independent of the frequency center. Cauchy's interpolation formula
gives, for \(|w|\le R<5\), the remainder

\[
 e(R)=\frac{AR}{5-R}\prod_{k=1}^{8}
 \frac{R^2+(k/8)^2}{25-(k/8)^2}.
\]

Radius .711 covers the normalized complex cells. Radius .9 and Cauchy circles
of radius .18 bound the first three derivatives of the interpolation error.
These error balls are added to all evaluations and derivatives. Data and
polynomial arithmetic errors are propagated separately by Arb.

For a real normalized coordinate \(a\),

\[
 K'(t_0+ha)=m_0+h^{-1}(\log U_0)'(a),\qquad
 K''(t_0+ha)=h^{-2}(\log U_0)''(a).
\]

Likewise
\(U_j(a+ib)/U_0(a)=e^{-im_0y}C(t_0+ha,y)\),
where \(y=h(j+b)\). Differentiating this ratio at fixed \(y\) gives the
centered phase version of \(D\). Absolute values are unaffected by that
phase. Adaptive subdivision is used only to sharpen these interval
evaluations; success always requires the stated strict interval comparison.

### 3. The finite envelope inputs

The following base-envelope rectangles all passed:

| Tilt interval | Frequency interval |
|---|---|
| \([0,3]\) | \([0,52]\) |
| \([3,4]\) | \([0,40]\) |
| \([4,5]\) | \([0,20]\) |
| \([5,6]\) | \([0,10]\) |
| \([6,7]\) | \([0,5]\) |
| \([7,13]\) | \([0,4]\) |

On their union the asserted bound is \(|C(t,y)|\le h(y)\). At a shared
tilt endpoint the larger-frequency rectangle is supplied by the preceding
strip. At zero frequency the verifier checks
\(\Re K''(t+iy)>1/16\) throughout the first frequency cell. Integrating
twice in the imaginary direction gives
\(|C(t,y)|\le e^{-y^2/32}\le h(y)\) there.

The same finite interpolation checks give

\[
 |C(t,y)|\le d_0(t)h(y)
\]

on the portions with \(t\in[6,13]\), \(y\ge3.5\), and with
\(t\in[12,13]\), \(y\ge1.75\), inside the rectangles in the table.

An additional 16 strips, generated with the first disk above, extend the
first of these bounds to

\[
 7\le t\le8,\qquad 3.5\le y\le25.
\tag{1}
\]

All 16 assertions passed in `positive_D_seed.py`. Together with the four
bounded contour-majorant iterations in `../beta2_right_work/high_frequency.py`,
(1) supplies the global high-frequency seed for \(7\le t\le8\).

The separate high-frequency argument uses the table's base-envelope checks
to establish \(|C|\le h\) at all omitted frequencies. It then continues the
stronger envelope to \(t\ge8\), and lowers its frequency threshold to
\(7/4\) for \(t\ge13\). That continuation is proved and checked in the
companion high-frequency note and scalar scripts.

### 4. Finite inputs for the right-tail Wronskian argument

Set

\[
 F(v)=v^{1+\beta v}M(v),\quad
 \lambda(t)=\sqrt{12}\,e^{t/2}/t,
\]

\[
 d'(z)=3/z+\beta(\log z+1)-1,\qquad
 l(t)=K'(t)+d'(t).
\]

The real assertions checked by `positive_cert.py` are

\[
 F'(v)<4,\quad |F''(v)|<12\quad(.1\le v\le1),
\]

\[
 l(t)<1.05\lambda(t),\qquad K''(t)<.6\lambda(t)
 \quad(1\le t\le13).
\tag{2}
\]

The small-child derivatives are evaluated directly from the transform and
its first two logarithmic derivatives:

\[
 J(v)=1/v+\beta(\log v+1)+K'(v),\quad
 F'=FJ,\quad F''=F[J^2-1/v^2+\beta/v+K''].
\]

For \(q=\sqrt{\lambda(t)}y\), put

\[
 H_0(q)=
 \begin{cases}
 e^{-.16q^2},&0\le q\le6,\\
 e^{-5.76}(6/q)^6,&q\ge6.
 \end{cases}
\]

The finite complex assertions are

\[
 |C(t,y)|\le H_0(q),\qquad
 |D(t,y)|\le .6\lambda(t)yH_0(q)
 \quad(12\le t\le13,\ 0\le y\le7/4).
\tag{3}
\]

At frequency zero the verifier checks
\(\Re K''(t+iy)>.32\lambda(t)\) and
\(|K''(t+iy)|<.59\lambda(t)\) on the first cell. Integrating in the
imaginary direction gives both assertions in (3), with strict margins in
the continuous ratios at zero.

Finally set

\[
 \sigma(t,y)=e^{iy/2}\frac{t}{t+iy},\qquad
 \delta(t,y)=d'(t+iy)-d'(t),
\]

\[
 E(t,y)=D(t,y)-l(t)(\sigma(t,y)-1)C(t,y)+\delta(t,y)C(t,y).
\]

The last finite check is

\[
 |E(13,y)|\le .04\lambda(13)yH_0(\sqrt{\lambda(13)}y)
 \quad(0\le y\le7/4).
\tag{4}
\]

To avoid cancellation at zero, differentiate the bracket in
\(E/C=K'(t+iy)-K'(t)-l(t)(\sigma-1)+\delta\).
After division by \(i\), its derivative in \(y\) is

\[
 K''(t+iy)-l(t)\sigma(t,y)\left(\frac12-\frac1{t+iy}\right)
 +d''(t+iy).
\]

Its modulus is certified below \(.04\lambda(13)\) on the first frequency
cell at \(t=13\). Together with (3) this proves (4) there. Elsewhere the
original expression for \(E\) is checked directly. All assertions
(2)--(4) passed. These are exactly S1--S4 in
`beta2_right_tail_wronskian.md`, with \(M(1)<1.2\) supplied by Section 1.

### 5. Fixed-tilt inversion on the remaining compact interval

For each of the 144 real strips in \([7,13]\), fix its center \(t_0\)
and let \(x\) range over
\([K'(t_0-h/2),K'(t_0+h/2)]\). The tilt remains fixed as \(x\) varies.
Use the interpolation polynomials to integrate

\[
 \Re\int_0^{3.5}y^2e^{-ixy}C(t_0,y)\,dy.
\]

On each frequency cell expand the remaining phase around the cell center
through degree nine and integrate the resulting polynomial exactly. Its
remainder is bounded by
\(2(|x-m_0|h/2)^{10}/10!\); the code also checks
\(|x-m_0|h<1\). Add the interpolation remainder multiplied by the cell
length and largest \(y^2\) on the cell. Uncertainty in the whole interval
of \(x\) is retained in every coefficient.

The high-frequency continuation supplies the omitted absolute integral

\[
 d_0(t_0)\int_{3.5}^\infty y^2(1+y^2/160)^{-5}\,dy.
\]

The latter integral is computed by the usual integration-by-parts recurrence
for \(\int(1+w^2)^{-k}dw\). All 144 finite comparisons passed, with smallest
displayed difference between the truncated lower bound and this tail bound
greater than \(0.00174451968622\).

The mean endpoints were separately enclosed:

\[
\begin{aligned}
 K'(7)&=8.6733617284443566285879042813783572\ldots<87/8,\\
 K'(13)&=164.4052723123619065892288165728377395\ldots.
\end{aligned}
\]

Thus these strips overlap the existing compact interval and meet the analytic
right-tail theorem exactly at \(K'(13)\). With the global high-frequency
envelope proved separately, fixed-tilt inversion establishes strict negative
logarithmic curvature throughout \([K'(7),K'(13)]\).

### Run records

`run_beta2_positive.py` verifies the positive disk comparisons, all 204 primary
strips, the 16 extra high-frequency seed strips, the 144 inversion inequalities,
and the endpoint overlaps. The main positive grid was first generated in
364.97 seconds and the extra seed in 40.81 seconds. Cached-data verification
of the finite inequalities takes about ten seconds. The integrated driver
`run_beta2_global.py` also invokes the left-tail, original compact,
Wronskian-scalar and high-frequency verifiers.



\clearpage

# IV. The entire right tail


### Status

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

Thus \(I=e^d M\), \(I'/I=l\) on the positive real axis,

\[
d'(z)=3/z+\beta(\log z+1)-1,\quad
d''(t)=\beta/t-3/t^2,
\quad I''/I=l^2+l'.
\]

The target is strict log-concavity at every tilted mean \(K'(t)\), \(t\ge 13\).

### Finite inputs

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

For \(z=t+iy\), define

\[
C(t,y)=M(t+iy)/M(t),\quad D(t,y)=\partial_tC(t,y),
\quad \sigma(t,y)=e^{iy/2}\frac{t}{t+iy},
\quad \delta(t,y)=d'(t+iy)-d'(t),
\]

and the Wronskian error

\[
E(t,y)=D(t,y)-l(t)(\sigma(t,y)-1)C(t,y)+\delta(t,y)C(t,y).
\]

Put \(Y=7/4\), \(q=\sqrt{\lambda(t)}y\), and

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

At zero frequency the ratios divided by \(y\) are interpreted by continuous extension. Strict margins should be certified there, using the corresponding transform derivatives.

The separately proved high-frequency input for the final inversion is

\[
|C(t,y)|\le .0005e^{-(t-7)}h(y),\quad
h(y)=(1+y^2/160)^{-5},
\quad t\ge13,\quad y\ge Y.
\tag{HF}
\]

### 1. Small positive arguments

From (S0), convexity and \(K\ge 0\),

\[
0\le K'(v)\le K(2v)/v\le .36v\quad(0<v\le.1).
\]

Also \(K''(v)<1\) throughout this interval. One elementary bound is obtained from

\[
M''(v)\le
\frac{M(v+.15)+M(v-.15)-2M(v)}{.15^2}
\le
\frac{e^{.09(.25)^2}+e^{.3(.15)\log1.15}-2}{.15^2}<1,
\]

and \(K''\le M''/M\le M''\).

Writing \(a=\beta v \log  v+K(v)\le 0\), direct differentiation gives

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

For \(L=-\log  v\ge \log 10\), the positive terms in the last bracket are at most

\[
e^{-L}[1.72+\beta^2(L-1)^2]
\le .172+4\beta^2e^{-3}<.76,
\]

whereas \(\beta (2L-3)>2.75\). Consequently,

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

To verify it, expand \(e^a\le 1+a+a^2/2\), multiply by the positive bracket in \(F'\), and use \(K+vK'\le .45v^2\). The coefficient of \(v^2\log ^2v\) is at most \(1.5\beta ^2+.45/(\log 10)^2<4.5\). The function \(g\) is positive for every positive \(v\), since its quadratic part in \(v \log  v\) is bounded below by \(1-\beta ^2/4.5>0\).

Finally, \(F'>0\) for all positive arguments: \(K'\ge 0\) and

\[
1/v+\beta(\log v+1)\ge\beta(2-\log\beta)>0.
\]

### 2. Real lower bound and small-child concentration

For \(a=t/2\), the real convolution identity is

\[
1=\lambda(t)^2\int_0^aF(v)W_t(v)\,dv,
\qquad W_t(v)=F(t-v)/F(t).
\tag{3}
\]

For every \(t\ge 12\),

\[
K'(t)>\lambda(t)-\beta t/2-3.
\tag{4}
\]

Here is a direct proof, without a continuation hypothesis. Put \(w=\log F\). Since \(w''=K''+\beta /t-1/t^2>0\) on \([t/2,t]\), convexity gives \(w(t-v)-w(t)\ge -w'(t)v\). If (4) failed, then

\[
w'(t)\le\lambda-\beta\log\lambda+A_t,
\quad A_t=\beta(\log\sqrt{12}+1)-3+1/t.
\]

Use \(F(v)\ge v \exp (\beta v \log v)\) and \(\exp  x\ge 1+x\) in (3), and set \(r=\lambda v\). The result is

\[
1\ge\int_0^{\lambda t/2}
r e^{-r}\left[1+\frac{\beta r\log r-A_tr}{\lambda}\right]dr.
\]

The full integral equals

\[
1+\frac{2\beta(3/2-\gamma)-2A_t}{\lambda}
>1+1.30/\lambda.
\]

The omitted gamma/logarithmic tail is less than \(.1/\lambda \) for \(t\ge 12\) (the lower limit is already greater than 698; this follows directly by \(|\log  r|\le r\) and the explicit incomplete gamma integrals). This is a contradiction.

Define

\[
D_0(t)=\beta t/2+3-\beta(\log t+1)-1/t
=\beta\log\lambda+3-\beta(1+\log\sqrt{12})-1/t.
\]

For \(t\ge 13\), elementary differentiation shows

\[
D_0(t)\le .045\lambda(t),\qquad t\le\lambda(t).
\tag{5}
\]

For \(0\le v\le 1\), integrate the lower bound \(w'(t-r)\ge \lambda (t)e^{-r/2}-D_0(t)\) to obtain

\[
W_t(v)\le\exp\{-2\lambda(1-e^{-v/2})+D_0(t)v\}.
\]

Consequently, with \(r_t=.975\lambda -D_0(t)\),

\[
W_t(v)\le e^{-r_tv},\quad r_t\ge.93\lambda
\quad(0\le v\le.1),
\qquad
W_t(v)\le e^{-.74\lambda v}\quad(0\le v\le1).
\tag{6}
\]

The second bound uses \(2(1-e^{-1/2})>.7869\). Since \(w''>0\) on \([1,\infty )\), symmetry and convexity give

\[
F(v)W_t(v)\le F(1)e^{-.74\lambda}<1.2e^{-.74\lambda}
\quad(1\le v\le t/2).
\tag{7}
\]

For reference, under the tilted smaller-child law with density \(\lambda ^2F(v)W_t(v)\), these estimates imply

\[
\Pr_t\{v>1\}\le .6t\lambda^2e^{-.74\lambda},
\qquad \mathbb E_t e^v\le1+2.6/\lambda.
\tag{8}
\]

For the latter, use \(e^v\le 1+ve^v\). The contribution to \(E[ve^v]\) from \(v\le .1\) is at most \(2\lambda ^2/(r_t-1)^3<2.537/\lambda \). The contribution from \(.1\le v\le 1\) is at most

\[
1.2\lambda^2\int_{.1}^\infty v^2e^{-(.74\lambda-1)v}\,dv<.002/\lambda,
\]

and the remainder is bounded by \(.3t^2\lambda ^2 \exp (t/2-.74\lambda )\), which is negligible. All inequalities improve as \(\lambda \ge \lambda (13)>177.23\) increases.

### 3. Continuing the real upper bound

The finite upper bound in (S2) continues to every \(t\ge 13\):

\[
.94\lambda(t)<l(t)<1.05\lambda(t).
\tag{9}
\]

The lower bound follows directly from (4). For the upper bound, argue at a first contact with \(l=1.05\lambda \). All earlier arguments at least 1 satisfy the proposed bound. The identity \(I''=F'*F'\) gives

\[
\frac{I''(t)}{I(t)}
\le\lambda^2(1.05+1/\lambda)A_0(t),
\quad
A_0(t)=\lambda\int_0^{t/2}F'(v)W_t(v)\,dv.
\]

We claim \(A_0<1.03\). On \((0,.1)\) use (2) and (6), and extend the positive polynomial-logarithmic majorant to infinity. Writing \(r=r_t\), the integral is at most

\[
\frac\lambda r+
\frac{\beta\lambda}{r^2}(3-2\gamma-2\log r)
+\frac{9\lambda}{r^3}\left[(3/2-\gamma-\log r)^2+\psi'(3)\right]
\le1/.975.
\tag{10}
\]

The last inequality is elementary. After subtracting \(1/.975\) and multiplying by \(r^2/\lambda \), bound \(D_0r/(.975\lambda )\le D_0\), use \(.93\lambda \le r\le \lambda \), and note that \((\log \lambda -(3/2-\gamma ))^2/\lambda \) decreases on this range. At \(\lambda =\lambda (13)\) the resulting upper bound is below \(-5.2\), and it decreases thereafter. Here \(\psi '(3)=\pi ^2/6-5/4\).

The contribution of \(.1\le v\le 1\) to \(A_0\) is at most \((4/.74)e^{-.074\lambda }<.00002\). By (7) and the first-contact bound, the remaining contribution is at most \(.6t\lambda (1.05\lambda +1)e^{-.74\lambda }\). Thus \(A_0<1.03\). But \(l'=K''+d''>0\) at these tilts, whereas

\[
I''/I=l^2+l'>1.05^2\lambda^2
>\lambda^2(1.05+1/\lambda)1.03,
\]

a contradiction.

### 4. The exact Wronskian equation

Since \(F(0)=0\) and \(F'(0)=1\), one has \(I''=F'*F'\). Deform this convolution through \(a=t/2\) and \(a+iy\), and integrate each real horizontal part once by parts. This yields

\[
I''(z)=2F(z)+2\int_0^aF''(v)F(z-v)\,dv
-2F'(a)F(z-a)+\int_a^{a+iy}F'(v)F'(z-v)\,dv.
\tag{11}
\]

The logarithmic singularity of \(F''\) at zero is integrable. Thus no nonintegrable endpoint derivatives occur.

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

This formula can be derived entirely in terms of \(I,I',M,M'\); it does not require division by a possibly vanishing complex transform. Algebraically, where that division is legitimate, \(E=C[l(z)-\sigma l(t)]\).

### 5. Bounds for the commutator

We simultaneously continue the three inequalities in (S3)–(S4) to \(t\ge 13\), \(0\le y\le Y\). Under these bounds at previous tilts,

\[
K''(t)\le.6\lambda(t).
\tag{14}
\]

For \(0\le v\le t/2\), one has \(|P_z(v)|\le 1\). Indeed the relevant real logarithmic derivative difference is

\[
\frac\beta2\log(1+(y/s)^2)
-\frac1s\frac{(y/s)^2}{1+(y/s)^2}\ge0
\quad(s\ge t/2).
\]

For \(v\le 1\),

\[
|P_z(v)-1|\le .15yv.
\]

Also \(|d \log H_0/d \log q|\le 11.52\) and \((\log \lambda )'<1/2\), so

\[
H_0(\sqrt{\lambda(t-v)}y)\le e^{2.88v}H_0(q).
\]

It follows that, for \(v\le 1\),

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

For \(v\le .1\), combine (1) with \(r_t-2.88\ge .91\lambda \). Extending the logarithmic integral to infinity and correcting its exponentially small negative tail gives

\[
A_{1,\mathrm{small}}
\le \frac\beta{.91^2}
[2\log(.91\lambda)-5+2\gamma]+10^{-10}.
\]

For \(.1\le v\le 1\), use (S1), (6), and \(.74\lambda -2.88\ge .72\lambda \); the contribution is at most

\[
\frac{12}{.72^2}(1+.072\lambda)e^{-.072\lambda}<.001.
\]

The coefficient of \(\log \lambda \) in the first bound is less than \(4.141\), and its constant term is less than \(-8.35\). This proves (16).

Every remainder term retains a factor \(y\). For \(v\ge 1\), use

\[
|D(r,y)|=|\operatorname{Cov}_r(X,e^{iyX})|
\le yK''(r)\le .6\lambda(t)y,
\]

and

\[
|P_z(v)-1|\le(2\beta/t+4/t^2)vy.
\]

By (7), \(|F''(v)|W_t(v)\le 2.4\lambda ^2e^{-.74\lambda }\) on this portion; the bounds (9), (14) justify the derivative estimate. The endpoint is handled in the same way. The vertical integral in (13) has length \(y\), and \(|F'(a+ir)|\le 2\lambda |P(a+ir)|M(a)\) for \(0\le r\le Y\). The latter follows from the real first absolute moment and the elementary logarithmic-derivative bound on \(P\). Concavity of \(\Re (z \log z)\) gives the same exponential-power comparison as on the real segment; the remaining algebraic ratio costs at most \(1+4Y^2/t^2\).

Since \(H_0(q)\ge 5/\lambda ^3\) on this frequency strip, and \(t\le \lambda \), all \(v\ge 1\), endpoint and vertical contributions together are bounded by

\[
.001\lambda yH_0(q).
\tag{17}
\]

Explicitly, after division by \(\lambda yH_0\), the integral over \(v\ge 1\), endpoint term and vertical integral are bounded respectively by

\[
.037\lambda^9e^{-.74\lambda},\qquad
.077\lambda^7e^{-.74\lambda},\qquad
.516\lambda^6e^{-.74\lambda}.
\]

For the first bound use \(|F''|W\le 2.4\lambda ^2e^{-.74\lambda }\), the commutator bound \(.602\lambda vy\), integrate \(v\) to \(t/2\), and then use \(t\le \lambda \) and \(H_0\ge 5/\lambda ^3\). For the endpoint use \(F'(a)W(a)\le 1.272\lambda e^{-.74\lambda }\). For the vertical term the algebraic-power ratio is at most \(1+4Y^2/t^2<1.073\); the two derivative factors each cost at most \(2\lambda \). The sum is less than \(.001\) at \(\lambda (13)\) and decreases thereafter. This estimate also covers \(y\downarrow 0\), because the factor \(y\) was retained before division.

### 6. Closing the Wronskian and Fourier bounds

On \(t\ge 13\), \(y\le Y\),

\[
\Re[(1+\sigma)l+\delta]\ge1.53\lambda.
\tag{18}
\]

Indeed \(\Re \delta \ge 0\), while

\[
\Re\sigma\ge\frac{\cos(Y/2)}{1+(Y/13)^2}
\]

and (9) applies. Further, \(|\sigma |\le 1\), \(|\sigma -1|\le y/2\), \(|\partial_t \sigma |\le y/t^2\), and \(l'\le .6\lambda +\beta /t\). Therefore the first forcing term in (12) is bounded by \(.307\lambda  yH_0(q)\).

Combining (15)–(17), the total forcing in (12), divided by \(\lambda yH_0(q)\), is at most

\[
(.6+.15/\lambda)(4.15\log\lambda-8)+.308
<.04(1.53\lambda-2.4).
\tag{19}
\]

At \(\lambda =\lambda (13)\) the two sides are respectively less than \(8.412\) and greater than \(10.751\). The derivative of the left side with respect to \(\lambda \) is at most \(2.49/\lambda \), whereas that of the right side is \(.0612\). Thus the difference increases thereafter.

For fixed \(y\), the logarithmic derivative in \(t\) of \(\lambda yH_0(\sqrt{\lambda}y)\) is at least \(-2.4\) (use the one-sided derivatives at the join). Equations (18)–(19) therefore exclude a first contact with the bound \(|E|=.04\lambda yH_0\).

Returning to the definition of \(E\),

\[
D=l(\sigma-1)C+E-\delta C,
\qquad |\delta|\le(\beta/t+3/t^2)y.
\]

Consequently \(|D|<.566\lambda yH_0<.6\lambda yH_0\), excluding a derivative-bound contact.

For \(G=e^{-iyK'(t)}C\), one has \(\partial_y G=i e^{-iyK'(t)}D\). Direct elementary bounds on \(\sigma \) give

\[
l\Im\sigma\ge
\begin{cases}
.393\lambda y,&q\le6,\\
.333\lambda y,&0\le y\le Y.
\end{cases}
\]

Thus, at a putative modulus contact \(|G|=H_0\), its outward derivative is at most \(-.352\lambda yH_0\) in the Gaussian range and \(-.292\lambda yH_0\) afterward. These are strictly below the envelope derivatives, respectively \(-.32\lambda yH_0\) and \(-6\lambda yH_0/q^2\) (the latter coefficient is at most \(1/6\)). A first contact in \(t\) is therefore impossible, since at that tilt the modulus cannot touch the envelope from below as a function of \(y\). At zero frequency use the continuous ratios: from \(E/y\to i[l'-(.5-1/t)l]\), the variance has a strict lower bound exceeding \(.32\lambda \) and an upper bound below \(.6\lambda \). These strict margins start the continuation there as well.

This establishes all three bootstrap inequalities for every \(t\ge 13\) on the stated frequency strip.

### 7. Positivity of the inversion integral

It is enough to show

\[
\Re\int_0^\infty q^2G(t,q)\,dq>0,
\]

because this makes the centered tilted density's second derivative at zero strictly negative. Undoing the fixed tilt preserves the sign of logarithmic curvature.

Let \(G_*\) solve

\[
\frac{dG_*}{dq}=\frac{i l(t)}{\sqrt\lambda}(\sigma-1)G_*,\qquad G_*(0)=1.
\]

For \(q\le 6\),

\[
e^{-.2625q^2}\le|G_*|\le e^{-.1965q^2},\qquad
|\arg G_*|\le\frac{1.05q^3}{24\sqrt\lambda}.
\]

The phase bound follows from \(1-\Re \sigma \le y^2/8\); \(\sigma \) is the characteristic function of \(1/2-E/t\) with \(E\) standard exponential. Variation of constants and the total error \(.041\lambda yH_0\) give

\[
|G-G_*|\le
\frac{.041}{2(.1965-.16)}
(e^{-.16q^2}-e^{-.1965q^2}).
\]

At the worst tilt \(t=13\), the central positive integral is at least

\[
\int_0^6q^2e^{-.2625q^2}dq>3.29379.
\]

The phase loss is at most

\[
\frac{1.05^2}{1152\lambda(13)}
\int_0^\infty q^8e^{-.1965q^2}dq<.04752.
\]

The integrated differential-equation error is below \(1.03149\). The power part of \(H_0\) costs at most

\[
\int_6^\infty q^2e^{-5.76}(6/q)^6dq
=72e^{-5.76}<.22689.
\]

Finally (HF) costs at most

\[
\lambda(t)^{3/2}(.0005)e^{-(t-7)}
\int_0^\infty y^2(1+y^2/160)^{-5}dy<.36317.
\]

This decreases with \(t\); the beta integral is less than \(124.183\). The total remaining margin is greater than

\[
3.29379-.04752-1.03149-.22689-.36317>1.6247.
\]

Thus the right-tail log curvature is strictly negative at every \(K'(t)\), \(t\ge 13\); the finite seed and high-frequency certificates required above have all passed.

### High-frequency overlap at the boundary

The low-frequency envelope is compatible with (HF) at \(y=7/4\): at \(t=13\),

\[
H_0(\sqrt{\lambda(13)}\,7/4)<9.194\cdot10^{-7},
\]

whereas the right side of (HF) exceeds \(1.1272\cdot 10^{-6}\). Their ratio is a constant times \(t^3e^{-t/2}\), whose logarithmic derivative \(3/t-1/2\) is negative. The scalar moment bound (8) supplies the required horizontal contraction in the separate high-frequency proof.

### Monotonicity reductions in the scalar checker

The companion script checks endpoint arithmetic with outward rounding; the unbounded ranges reduce to those endpoints as follows.

- \(\lambda \) increases and \(t/\lambda \) decreases for \(t\ge 13\). The ratio \(D_0/\lambda \) decreases because \(D_0'\le \beta /2\) while \(D_0(\lambda '/\lambda )\ge D_0(13)(1/2-1/13)>\beta /2\). The same argument applies to the lower-bound deficit \(D_0+1-2/t\) for \(l\), using derivative upper bound \(\beta /2+3/13^2\).
- In (10), the reduced upper bound is the sum of a negative multiple of \(\log \lambda \), a constant, and \(9[(\log \lambda -\psi (3))^2+\psi '(3)]/(.93\lambda )\). The final term decreases because \(\log \lambda -\psi (3)>2\) on this range.
- Every discarded gamma tail is an explicitly displayed polynomial times an exponentially decreasing function. The expressions used in the checker decrease beyond their displayed lower endpoint; for instance \((1+.072\lambda )e^{-.072\lambda }\) decreases for positive \(\lambda \), and \(\lambda ^j e^{-.74\lambda }\) decreases for every \(j\le 9\) once \(\lambda \ge \lambda (13)>9/.74\).
- The middle contribution to \(\lambda  E_t[ve^v]\) is a sum of positive multiples of \(\lambda ^3(.74\lambda -1)^{-j}e^{-.074\lambda }\), \(j=1,2,3\); its logarithmic derivative is at most \(3/\lambda -.074<0\).
- The strict forcing comparison (19) uses the derivative comparison stated immediately after it. The central damping lower bound increases with \(t\), since \(1/t\) and \(1/\lambda \) decrease. The whole-strip damping and all algebraic error bounds improve for the same reason.
- The high-frequency inversion cost has logarithmic derivative \((3/2)(1/2-1/t)-1<0\). The phase loss is proportional to \(1/\lambda \). All remaining inversion-budget terms are constants.


\clearpage

# V. Positive-tilt high frequencies


Research calculation, 8 December 2026. This note supplies the high-frequency
estimates used with the compact and low-frequency certificates. The scalar
certificates are high_kernel_constants.py and high_frequency.py. The finite
complex rectangles are certified separately by positive_cert.py and
positive_D_seed.py in the companion beta2_work directory.

Write \(B=12/7\), \(M(z)=\mathbb Ee^{zX}\), \(K(t)=\log M(t)\), and

\[
F(z)=z^{1+Bz}M(z),\quad
\lambda(t)=\sqrt{12}\,e^{t/2}/t,\quad
C(t,y)=M(t+iy)/M(t).
\]

The desired envelopes are

\[
h(y)=(1+y^2/160)^{-5},\qquad
D(t)=.0005e^{7-t}.
\tag{1}
\]

The combined certificates and argument below establish

\[
\begin{array}{ll}
|C(t,y)|\le h(y),&0\le t\le13,\quad y\ge0,\\[2pt]
|C(t,y)|\le D(t)h(y),&7\le t\le13,\quad y\ge3.5,\\[2pt]
|C(t,y)|\le D(t)h(y),&t\ge13,\quad y\ge1.75.
\end{array}
\tag{2}
\]

The last continuation also uses the real smaller-child estimates and the
independent low-frequency estimate in beta2_right_tail_wronskian.md.
These estimates concern the same original \(X\) scale as this note.

### 1. Exact contour inequality

Put \(P(z)=z^{1+Bz}\), \(z=t+iy\), and \(a=t/2\).
The transformed convolution is

\[
F(z)=\frac{6e^z}{z^2}\int_0^zF(u)F(z-u)\,du.
\]

Deform its path through \(a\) and \(a+iy\). The two horizontal pieces
give the smaller-child posterior

\[
p_t(v)=\lambda(t)^2\frac{F(v)F(t-v)}{F(t)},\qquad 0<v<t/2,
\tag{3}
\]

which is a probability density, and the exact identity

\[
C(t,y)=\rho\,\mathbb E_t[R_z(v)C(t-v,y)]+\mathcal V(t,y),
\]

\[
\rho=e^{iy}(t/z)^2,\qquad
R_z(v)=\frac{P(z-v)P(t)}{P(z)P(t-v)}.
\tag{4}
\]

For all \(t>0\), \(|R_z(v)|\le2\). The algebraic power in \(P\) costs
at most \(t/(t-v)\le2\), while its exponential power costs at most one,
by integration of the real part of \(B(1+\log z)\) horizontally.
In fact

\[
|R_z(v)|\le1\quad\hbox{if }t-v\ge 2/B=7/6.
\tag{5}
\]

To see this, at \(s>0\),

\[
\Re(\log P)'(s+iy)-(\log P)'(s)
=\frac B2\log(1+(y/s)^2)
-\frac1s\frac{(y/s)^2}{1+(y/s)^2}\ge0
\]

when \(s\ge2/B\). Integrate with a minus sign from \(t-v\) to \(t\).
In particular (5) applies to every smaller child when \(t\ge3\).

Define

\[
\alpha=B\log2-1>0,\qquad
A(t)=e^{-\alpha t+2K(t/2)-K(t)}.
\tag{6}
\]

Convexity of \(K\) shows that \(A\) is decreasing.
If the global envelope \(h\) is available at tilt \(t/2\), the vertical
piece satisfies

\[
|\mathcal V(t,y)|\le A(t)h(y)H(t,y),
\tag{7}
\]

where the exact positive kernel is

\[
H(t,y)=\frac6{(t^2+y^2)^{3/2}}
\int_0^y
\sqrt{(t^2/4+r^2)(t^2/4+(y-r)^2)}
\frac{h(r)h(y-r)}{h(y)}\,dr.
\tag{8}
\]

For (7), the exponential powers of \(P\) contribute at most
\(2^{-Bt}\). Indeed
\(r\mapsto\Re[(a+ir)\log(a+ir)]\) is concave, and its symmetric sum
is maximal at \(r=y/2\). The remaining algebraic powers give exactly
the square-root factor and denominator in (8).

### 2. Scalar kernel certificates

Set \(u=r/y\), \(v=1-u\), \(X=y^2/160\), and \(c=t^2/(4y^2)\).
Then

\[
H(t,y)=6\int_0^1
\frac{\sqrt{(u^2+c)(v^2+c)}}{(1+4c)^{3/2}}
\left(\frac{1+X}{(1+Xu^2)(1+Xv^2)}\right)^5\,du.
\tag{9}
\]

The algebraic factor in (9) is at most \(1/4\), uniformly in
\(c\ge0\) and \(u\in[0,1]\). To verify this, put \(p=u(1-u)\).
The square of its numerator is \((p-c)^2+c\), a convex function of
\(p\in[0,1/4]\). At \(p=1/4\) the claimed bound reduces to
\((1+4c)^{-1/2}\le1\). At \(p=0\) it reduces to
\[
16c(1+c)\le(1+4c)^3,
\]
whose difference is \(1-4c+32c^2+64c^3>0\).

The script uses symmetry and 4096 cells on \([0,1/2]\). On a cell
\([u_0,u_1]\), let \(m=u_0^2\), \(n=(1-u_1)^2\). The rational factor
is bounded above by
\[
R_{m,n}(X)=\frac{1+X}{1+(m+n)X+mnX^2}.
\]
For \(m>0\), its maximum on \(X\ge X_0\) occurs at \(X_0\) or at
\[
X_*=\sqrt{1+(1-m-n)/(mn)}-1.
\]
For \(m=0\), its supremum is \(1/n\). These are elementary
one-variable derivative tests. Arb evaluates the resulting upper
Riemann sum with outward rounding.

Using the uniform algebraic bound gives the certified estimate

\[
\boxed{H(t,y)<4.5\quad(t>0,\ y>0).}
\tag{10}
\]

The actual computed upper bound is less than 4.456736.

For a sharper bound on \(0<t\le T,\ y\ge Y\), drop the denominator
\((1+4c)^{3/2}\), replace \(c\) by \(T^2/(4Y^2)\), and maximize the
rational factor over \(X\ge Y^2/160\) separately in each cell.
The same script certifies the following ceilings:

| \(T\) | \(Y\) | \(H(t,y)\) below |
|---:|---:|---:|
| 3 | 52 | .42 |
| 4 | 40 | 1.05 |
| 5 | 20 | 4 |
| 6 | 10 | 5.9 |
| 7 | 5 | 14 |
| 13 | 4 | 54 |

These ceilings are deliberately loose enough for a short certificate.

### 3. The base envelope through tilt 13

The positive transform disk certifies

\[
A(3)<.35,\quad A(4)<.147,\quad A(5)<.03,\quad
A(6)<.0013,\quad A(7)<.0000035.
\tag{11}
\]

The checks appear in high_frequency.py. At zero \(A(0)=1\).
Use the following frequency thresholds, each valid up to the specified
right endpoint:

| Tilt interval | Frequency threshold |
|---|---:|
| \([0,3]\) | 52 |
| \([3,4]\) | 40 |
| \([4,5]\) | 20 |
| \([5,6]\) | 10 |
| \([6,7]\) | 5 |
| \([7,13]\) | 4 |

The finite rectangle certificate proves \(|C(t,y)|\le h(y)\) below
these thresholds. For a first violation at a larger frequency, all
horizontal arguments have the same frequency and all vertical arguments
have smaller frequencies. At first contact they therefore obey \(h\).
Equations (4)-(8), monotonicity of \(A\), and the scalar table give a
strict contraction. The six certified upper bounds for the
horizontal-plus-vertical ratio are, respectively,

\[
.427,\quad .378,\quad .647,\quad .442,\quad .681,\quad .914.
\tag{12}
\]

For the first strip use \(2t^2/(t^2+y^2)\); for the remaining strips use
\(t^2/(t^2+y^2)\), by (5).
This excludes first contact and proves the first line of (2).
The case \(t=0\) is also supplied by the existing untilted certificate.

### 4. A bounded number of contour iterations

To construct a stronger seed, restrict for now to \(0\le t\le8\) and
\(y\ge25\). Start with the already established bound
\[
|C(t,y)|\le B_0(t)h(y),\qquad B_0(t)=1.
\]
For \(t\ge3\), equations (4), (5), (7), and (10) imply
\[
|C(t,y)|/h(y)
\le\frac{t^2}{t^2+625}\,
\mathbb E_t[B_n(t-v)]+4.5A(t)
\tag{13}
\]
whenever \(B_n\) is an upper bound at all smaller tilts.
Take the minimum of the right side and 1, and retain the bound 1
for \(t\le3\). Each iteration is a true upper bound; no assertion
about convergence of the iterations is used.

The script represents \(B_n\) by constants on parent blocks of width
\(\Delta=1/32\). It encloses the expectations in (13) by positive
upper Riemann sums with integration-cell width \(\delta=1/512\).
Here is the justification of those sums.

First \(F\) is increasing on the positive axis. Indeed
\[
(\log F)'(r)=1/r+B(1+\log r)+K'(r)
\ge B(2-\log B)>0,
\]
because \(K'(r)\ge0\), and the minimum of the first two terms occurs
at \(r=1/B\). Also
\[
(\log F)''(r)=K''(r)+B/r-1/r^2\ge0\qquad(r\ge1/B).
\tag{14}
\]
For a parent block \([T,T+\Delta]\) with \(T\ge3\), and for
\(v\le(T+\Delta)/2\), the ratio \(F(t-v)/F(t)\) decreases in \(t\)
by (14). All arguments concerned exceed
\((3-\Delta)/2>1/B\).
Finally \(\lambda(t)^2=12e^t/t^2\) increases for \(t\ge2\).

Consequently, on an integration cell \(v\in[a,b]\),
\[
p_t(v)\le
\lambda(T+\Delta)^2\,\frac{F(b)F(T-a)}{F(T)}.
\tag{15}
\]
The integration is enlarged from \([0,t/2]\) to
\([0,(T+\Delta)/2]\), which only increases a positive upper sum.
If \(v\) belongs to the \(j\)-th interval of width \(\Delta\), the
child tilt \(t-v\) belongs to the union of the two parent blocks
with indices \(i-j-1\) and \(i-j\). The script uses the larger of
their previous upper bounds.

All values of \(F\) in (15) are enclosed using the independently
certified positive transform disk. Four iterations of (13) give

\[
\sup_{7\le t\le8}\frac{B_4(t)}{D(t)}<.459528<1.
\tag{16}
\]

Thus \(|C|\le Dh\) for \(7\le t\le8,\ y\ge25\).
The separate finite rectangle certificate proves the same bound for
\(7\le t\le8,\ 3.5\le y\le25\). Together they give a global seed
on this tilt interval.

### 5. Finite continuation from tilt 8 through 13

Suppose the \(Dh\) bound has been continued up to a tilt \(t\ge8\).
For a horizontal child with \(t-v\ge7\), use
\[
D(t-v)/D(t)=e^v.
\]
For \(t-v<7\), use the base envelope \(h\).
The contour inequality divided by \(D(t)h(y)\), for \(y\ge3.5\),
is therefore bounded above by

\[
\frac{t^2}{t^2+3.5^2}
\left[
1+\mathbb E_t(e^v-1)
+\frac{\mathbb P_t(v>t-7)}{D(t)}
\right]+\frac{4.5A(t)}{D(t)}.
\tag{17}
\]

The expression overcounts the \(e^v\) contribution on the exceptional
event, which is harmless for an upper bound.
On each of the 160 parent blocks of width \(1/32\) in \([8,13]\),
the same upper sums (15) enclose
\(\mathbb E_t(e^v-1)\), using its right endpoint on each integration
cell. The exceptional probability is integrated from the smaller
threshold \(T-7\). Use \(D(T+\Delta)\) in the denominator and \(A(T)\)
in the numerator.

Every block satisfies a strict contraction. The largest certified
ratio in (17) is less than

\[
.947929<1.
\tag{18}
\]

First contact in the tilt is therefore impossible. The global seed
from Section 4 proves the second line of (2).

### 6. Continuation to every tilt beyond 13

The finite rectangle checks also prove \(|C|\le Dh\) on
\(12\le t\le13,\ 1.75\le y\le3.5\). Together with Section 5, this
gives the required global \(Dh\) seed above frequency \(1.75\)
on \([12,13]\).

The companion real-tilt argument proves, for all \(t\ge13\),

\[
\mathbb E_t e^v\le1+\frac{2.6}{\lambda},\qquad
\mathbb P_t(v>1)\le .6t\lambda^2e^{-.74\lambda},
\tag{19}
\]

\[
F(v)F(t-v)/F(t)\le1.2e^{-.74\lambda}
\qquad(1\le v\le t/2).
\]

At \(v=t/2\), equation (3) gives the exact identity
\[
A(t)=\frac t3\,p_t(t/2),
\]
so these same estimates imply
\[
A(t)\le .4t\lambda^2e^{-.74\lambda}.
\tag{20}
\]

At a first contact with \(Dh\), use the continued bound for \(v\le1\),
and the global \(h\) bound for \(v>1\). The horizontal contribution
is at most
\[
\frac{t^2}{t^2+Y^2}
\left[D(t)(1+2.6/\lambda)+.6t\lambda^2e^{-.74\lambda}\right]h(y),
\qquad Y=7/4.
\]
The vertical contribution is at most \(4.5A(t)h(y)\).

The saving in the main horizontal coefficient satisfies
\[
1-\frac{t^2}{t^2+Y^2}(1+2.6/\lambda)>\frac{.55}{t^2}.
\tag{21}
\]
Indeed \(\lambda(t)/t^2\) increases for \(t\ge13\), and the product
of the left side with \(t^2\) is increasing there. At 13 it exceeds
.5729903861, as checked by Arb.

After division by \(D(t)\), the two remainders together are at most
\[
\frac{2.4t\lambda^2e^{-.74\lambda}}{.0005e^{7-t}}
=400e^{-7}t^3\lambda^4e^{-.74\lambda}
<.365\lambda^7e^{-.74\lambda}.
\tag{22}
\]
Here \(e^t=\lambda^2t^2/12\) and \(t<\lambda(t)\) for \(t\ge13\).
The function \(\lambda^9e^{-.74\lambda}\) decreases throughout this
range. At 13 the bound
\[
.365\lambda^9e^{-.74\lambda}<6.893\cdot10^{-38}<.55
\tag{23}
\]
is certified. Thus (22) is smaller than the saving in (21).

The global \(h\) bound used above is supplied at earlier tilts by
the first two lines of (2), and thereafter by the independent
low-frequency envelope on \(y\le1.75\) and by \(D(t)h(y)\le h(y)\)
at larger frequencies. The low-frequency envelope was proved
independently of this high-frequency continuation. Thus induction
on bounded tilt intervals is not circular.
The uniform Fourier decay proved in Section 7 prevents a first contact
from escaping to infinite frequency.
The strict saving excludes contact and proves the last line of (2).

### 7. Uniform rapid decay on bounded tilt intervals

Here is a direct justification of the compactness assertion used for
first contact in the tilt. The already certified untilted envelope
gives \(|\phi(y)|=O(|y|^{-10})\), where \(\phi(y)=M(iy)\).
If \(|\phi(y)|\le C|y|^{-p}\) for large \(y\), symmetry in the
Beta(2,2) recursion gives

\[
\begin{aligned}
|\phi(y)|
&\le12\int_0^{1/2}u(1-u)
|\phi(uy)\phi((1-u)y)|\,du\\
&\le12C2^p y^{-p}
\int_0^{1/2}u|\phi(uy)|\,du\\
&\le12C2^p y^{-(p+2)}
\int_0^\infty r|\phi(r)|\,dr.
\end{aligned}
\]

The last integral is finite by the starting power-ten bound.
Iteration therefore gives decay of every fixed polynomial order.
After adjusting constants this is
\[
|\phi(y)|\le C_N(1+|y|)^{-N}
\]
for every \(N\).

Fix \(T>0\) and \(\varepsilon>0\). For each real \(y\), apply the
three-lines inequality on \(0\le\Re z\le2T\) to
\[
M(z)e^{\varepsilon(z-iy)^2}.
\]
On the imaginary boundary its modulus is at most
\[
C_N(1+|v|)^{-N}e^{-\varepsilon(v-y)^2}
\le C'_{N,\varepsilon}(1+|y|)^{-N}.
\]
For the last inequality use
\(1+|y|\le(1+|v|)(1+|v-y|)\), and absorb
\((1+|v-y|)^N e^{-\varepsilon(v-y)^2}\) into its finite supremum.
On the other boundary the modulus is at most
\(M(2T)e^{4\varepsilon T^2}\).
The analytic function is bounded on the closed strip because
\(|M(z)|\le M(\Re z)\) and all real exponential moments exist.

At \(z=t+iy\), with \(0\le t\le T\), the first boundary receives
three-lines weight at least \(1/2\). Since \(M(t)\ge1\), it follows that
\[
\sup_{0\le t\le T}|C(t,y)|
\le C''_{N,T,\varepsilon}(1+|y|)^{-N/2}.
\tag{24}
\]
In particular \(C(t,y)/h(y)\to0\) uniformly on every bounded tilt
interval. The same holds after division by the positive continuous
factor \(D(t)\). Thus a first violation at a finite tilt cannot
appear only at arbitrarily large frequencies.

### 8. Reproduction and dependencies

Run, with assertions enabled and python-flint 0.9.0 available:

    python3 high_kernel_constants.py
    python3 high_frequency.py

The first script is standalone. The second uses the companion disk.py
and positive_disk2500.pickle, with the certified parameters
\(R=14,L=512,d=.25,\log M_{\rm bound}=560\).
It regenerates every real \(F\)-grid enclosure on each run; no Fgrid
cache is used as a certificate input.

These scripts certify the scalar inequalities and real posterior
upper sums in this note. The base finite rectangles, the finite
\([7,8]\times[3.5,25]\) rectangle, the positive inversion strips, and
the low-frequency/real-tail estimates are separate named components.
All must be included when using (2) in a global density-curvature proof.


\clearpage

# VI. The original compact certificate


**Research note · 8 December 2026.** This computer-assisted argument awaits independent review. It treats a single parameter of the [binary beta family](beta-shape.md).

Let $U\sim\operatorname{Beta}(2,2)$, $H(u)=-u\log u-(1-u)\log(1-u)$, $\mu=\mathbb EH(U)=7/12$ and $\beta=1/\mu$. Take the centered finite-variance solution
\[
 X\stackrel d=UX_1+(1-U)X_2+C(U),\qquad C(u)=1-\beta H(u),
\]
with independent copies independent of the split, in the normalization of [Broutin and Holmgren, Theorem 2.1](https://arxiv.org/pdf/1102.2541#page=6). Write $f$ for its density and $\ell=\log f$.

**Theorem.** The density has a unique global maximum, at
\[
 -0.1525920397372382794 < m < -0.1525920397372382792.
\]
Moreover $\ell''<0$ on $[-5/4,87/8]$ and $\ell'''>0$ on $[-5/4,79/8]$. The total probability outside the interval of negative log curvature satisfies
\[
 4.0128\cdot10^{-25}<\Pr(X\notin[-5/4,87/8])<4.013\cdot10^{-25}.
\]
There the density is below $4.66\cdot10^{-12}$. This leaves open whether the far tails contain any smaller local maxima. The [Dirichlet left-tail theorem](beta-left-curvature.md) gives eventual strict log-concavity on the left without an explicit cutoff.

The [verifier](../scripts/check_beta2.py) uses Python with `python-flint==0.9.0` and a Linux fork process pool. Run `python3 scripts/check_beta2.py` from the repository root. It regenerates all data in memory. See the [recorded output](../results/beta2.txt).

### A compact transform bound

Let $M(t)=\mathbb E e^{tX}$. The [split-tree argument](split-shape.md#exponential-moments) gives all real exponential moments. We use $M(t)\le e^{2t^2}$ for $|t|\le4$. It suffices by induction over the finite tree sums and Fatou's lemma to verify
\[
 \mathbb E\exp\{tC(U)-4t^2U(1-U)\}\le1.
\]
For $1/8\le |t|\le4$ the code checks subintervals of length $1/64$. It partitions $[0,1/2]$ into cells of length $1/512$, uses symmetry, bounds the decreasing toll by endpoint values and uses the left endpoint for $u(1-u)$. Weights follow from the beta CDF $3u^2-2u^3$. The same mesh gives $\mathbb E C^2<0.05$. For $|t|\le1/8$ the exponent $W$ has mean $-0.8t^2$, is at most $1/8$ and satisfies $\mathbb E W^2\le2t^2(0.05+t^2)$. Taylor's theorem gives the desired bound. In particular $|M(z)|\le e^{32}$ for $|\Re z|\le4$.

### Fast moment recurrence

Set $F(z)=M(\mu z)$, $B(z)=\Gamma(2+z)F(z)$ and $a_n=[z^n]\Gamma(2+n+z)F(z)$. Then
\[
 [z^n]\Gamma(4+n+z)e^{-\mu z}F(z)
 =6\sum_{i+j=n}a_i a_j .
\]
Indeed, insert the split equation and expand in $x=zu$ and $y=z(1-u)$, replacing $z$ by $x+y$ in the gamma factor. For the term of bidegree $(i,j)$ integrate against the beta density with extra powers $u^{i+x}(1-u)^{j+y}$. The denominator $\Gamma(4+i+j+x+y)$ cancels at $i+j=n$.

The initial coefficients of $B$ are $1,1-\gamma$ with Euler's constant $\gamma$. In the recurrence factor the shifted gamma functions into $\Gamma(2+z)$ times rising factorials. At order $n\ge2$ the coefficient of the unknown $[z^n]B$ after rearrangement is $(n+3)!-12(n+1)!>0$. This yields coefficients through order 275. Division by $\Gamma(2+z)$ and rescaling give those of $M$.

### Frequency panels

Put $\phi(y)=M(iy)$ and $U_*(y)=y e^{i\beta y\log y}\phi(y)$ on the positive half-axis, with $U_*(0)=0$. The split equation gives
\[
 \tfrac16 y^2 e^{-iy}U_*(y)=(U_* * U_*)(y).
\]
Keep the first interval $[0,1]$ exact. On each unit interval $[n,n+1]$ for $1\le n<218$ approximate $U_*(n+z)$ by a polynomial $P_n(z)$ of degree below 80. We detail the changes to the [ordinary Quicksort construction, Section 6](../papers/shape/orders.tex).

Use nodes $z_i=(1+\cos((2i+1)\pi/160))/2$. The same Chebyshev remainder argument gives interpolation norm below 6 and uniform error for exact nodal values at most
\[
 e_n=\frac{2R(n+3)}{R-1/2}
 \frac{\exp(2R^2+\beta R(1+\log(n+3)))}{\rho^{80}-\rho^{-80}},
 \qquad \rho=2R+\sqrt{4R^2-1},
\]
with $R=1.48$ for $n=1$ and $R=2.45$ otherwise. The circle about $n+1/2$ stays in the right half-plane. For the complex argument $w$ there, use $|w|\le n+3$, $|\Re w\arg w|\le|\Im w|$ and $|\Im w\log|w||\le1/e$ when $|w|<1$.

For $n=1$ evaluate at the nodes using $M$ through degree 259 with error at most $2e^{32}2^{-260}$ before multiplying by the other factors. If $\epsilon_1$ bounds the nodal discrepancies, set $E_1=e_1+6\epsilon_1$.

At $n\ge2$ use the convolution equation at the nodes. The two terms involving the new polynomial add to
\[
 2\int_0^{z_i}U_*(v)P_n(z_i-v)\,dv .
\]
The remaining terms use already computed polynomials and the exact first cell. Polynomial pieces integrate by the factorial identity in Section 6. First-cell moments are integrals of $v^{k+1}e^{i\beta v\log v}\phi(v)$. Use $M$ through degree 254 with error at most $(4/3)e^{32}4^{-255}<10^{-125}$. In each power integral truncate the phase exponential before term 120, with error below $(2/e)^{120}/120!<10^{-180}$, and use the integration-by-parts recurrence of Section 6. The code adds the latter error to each integral before combination and the former to the resulting moment.

Let $W$ map the new monomial coefficients to the left side of the convolution equation minus the displayed new terms, and $T$ map coefficients to nodal values. Solve for candidate coefficients and recompute the residual using interval arithmetic. Let $\epsilon_n$ bound its maximum modulus times $6/n^2$. Denote uniform error and modulus bounds by $E_j,b_j$, with $E_0=0,b_0=1$. For each previous polynomial use the smaller of $j+1$ and the sum of absolute coefficients of $P_j((1+z)/2)$ plus $E_j$. The normalized error from the known parts is bounded by
\[
 D_n=\frac6{n^2}\sum_{j=0}^{n-1}(2b_j+E_j)
 \max(E_{n-1-j},\mathbf1_{\{j>0\}}E_{n-j}).
\]
Indeed the convolution difference is the convolution of the sum and the difference. For the first factor on panel $j$ the second argument lies in one of the indicated cells or in the new cell. The latter contribution uses the exact first factor twice, bounded by $2v$ for $0\le v\le1$, with integral at most one.

For $2\le n<8$ compute $T^{-1}$ by the discrete cosine formula for Chebyshev interpolation and enclose
\[
 A_n=\tfrac16(n+1)^2\|(WT^{-1})^{-1}\|_\infty<3.
\]
Apply this inverse to the nodal difference between the candidate and the interpolant of the true solution. The latter contributes at most $6e_n/n^2$ in normalized residual since the difference vanishes at nodes and the new integral has kernel mass at most one. Therefore use
\[
 E_n=e_n+6 A_n(\epsilon_n+D_n+6e_n/n^2).
\]
For $n\ge8$ directly absorb the new integral's error after interpolation, giving $E_n=(e_n+6(\epsilon_n+D_n))/(1-36/n^2)$. All 217 bounds are below $10^{-37}$.

### Fourier inversion and the maximum

Recompute $b_j$ with the common bound $10^{-37}$. Put $L=218$, $S=\sum_{j<L} b_j$ and $D=\sum_{i,j<L,\ i+j\ge L-2} b_i b_j$. For $J(T)=\int_L^T y^3|\phi(y)|\,dy$ convolution gives
\[
 J(T)\le6\left(D+2S J(T)/L^2+(J(T)/L^2)^2\right).
\]
The three terms count zero, one or two arguments above $L$, using $\int_L^T |U_*|\le J(T)/L^2$. The right side at $J=12D$ is strictly below $12D$, so continuity gives $J(\infty)\le12D<3.1\cdot10^{-27}$. Also $\|f'\|_\infty\le(S+12D/L^2)/\pi<27$.

For $0\le k\le3$ approximate $\pi f^{(k)}(x)$ by the real part of the positive-half-axis integral of $(-iy)^k\phi(y)e^{-ixy}$. On each frequency cell use 56-point Gauss–Legendre, recovering $\phi$ from the polynomial or, on the first cell, the Taylor polynomial through degree 159. On $[j/8,(j+1)/8]$ expand the spatial phase about its midpoint through degree 112. Multiplying the absolute error by $L^{3-k}$ gives at most
\[
 12D+\frac{4L(L+2)^3 e^{32}}{4^{112}}
 +2L^4\,10^{-37}+2L^4\frac{(L/16)^{113}}{113!}<3.6\cdot10^{-27}.
\]
The quadrature term uses the radius-two circle about each midpoint, with $|M(iw)|\le e^8$ and $|e^{-ixw}|\le e^{24}$ for $|x|\le12$. Taylor exactness through degree 111 and positive weights give the bound. The last two terms account for substitutions and the imaginary exponential remainder.

Add each error ball to the constant coefficient. On dyadic subintervals recenter the polynomials and check the signs of $f$, $ff''-(f')^2$ and, up to $79/8$, $f^2 f'''-3ff'f''+2(f')^3$ by interval evaluation. Positive powers of $\pi$ do not affect signs. The checks certify both curvature claims, opposite derivative signs at the stated mode bounds and $f(-1/8)>1.34$.

We also integrate the quadrature sum over $[l,r]=[-5/4,87/8]$, replacing the phase by
\[
 \int_l^r e^{-ixy}\,dx=\frac{e^{-ily}-e^{-iry}}{iy}.
\]
Every quadrature node is positive. The uniform inversion bound before the spatial expansion applies at every $x$ in this interval, so the error for the area before division by $\pi$ is at most $(r-l)\,3.6\cdot10^{-27}/L^3$. Subtracting the enclosed probability from one proves the two-sided bound in the theorem. At any exterior point with height $h$, the global derivative bound forces at least $h^2/54$ of probability farther out, by integrating the outward linear lower bound. Thus $h<4.66\cdot10^{-12}$ and the unique central maximum is the unique global maximum.

As an independent, coarser check, Taylor evaluation of $M(\pm3.4)$ through degree 259 with remainder $e^{32}(3.4/4)^{260}/(1-3.4/4)$ gives both $\Pr(X<-1.25)$ and $\Pr(X>2)$ below $1.30^2/54$ by Chernoff's inequality. This alone would suffice for uniqueness of the global maximum.
