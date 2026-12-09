# A quantitative left-tail certificate for Beta(2,2)

Computer-assisted research proof, 8 December 2026. All 94 finite transform
rectangles and every scalar comparison below passed with outward interval
arithmetic; see `beta2_left_output.txt`. The original compact certificate was
independently rerun successfully; see `compact_certificate.log`. The analytic
arguments still warrant independent mathematical review. No asymptotic
equivalent is used to replace any finite inequality.

## Statement and notation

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

## 1. Bounds for constructing the transform disks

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

### Certified analytic continuation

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

## 2. The finite transform assertions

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

## 3. Brascamp--Lieb continuation of the variance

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

## 4. All omitted negative-tilt frequencies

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

## 5. Stopped-tree inversion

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

## Reproduction

Python 3 with `python-flint==0.9.0` and assertions enabled is required.
`run_beta2_left.py` regenerates all intervals and runs every comparison.
The moments and transform grids are derived data; deleting their pickle
files forces regeneration. The original compact certificate remains a
separate dependency for extending the left-half-line result through
\(87/8\). This work makes no claim about \(x>87/8\).

The completed cached-data run took 52.76 seconds. The first generation of
2,500 moment coefficients at 22,000-bit precision took 1,756.8 seconds.
