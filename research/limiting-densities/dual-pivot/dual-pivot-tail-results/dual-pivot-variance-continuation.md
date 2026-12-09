# A conditional variance continuation for the dual-pivot left tail

Research calculation, 8 December 2026. The analytic implication below
reduces a useful global negative-tilt variance bound to finite premises.
The premises have been checked numerically, but are **not yet certified**.
This note does not establish density log-concavity.

Use the notation of dual-pivot-left-tail.md and put

\[
k(s)=\log\mathbb Ee^{-sX},\quad V(s)=k''(s),\quad
B(s)=\frac{19}{10}s\log s-k(s),\quad A(s)=e^{-B(s)}.
\]

## Conditional continuation

If the following inequalities hold:

\[
sV(s)<\frac9{20}\quad(0<s\le512),
\qquad
sV(s)<\frac9{20}-\frac2s\quad(64\le s\le512),
\tag{1}
\]

then the second inequality holds for all \(s\ge64\).

### Exact integral and Brascamp-Lieb estimate

For \(r_i>0\) set \(s=\sum r_i\) and \(Q(r)=s q(r/s)\).
The fixed-point equation gives

\[
A(s)=\frac2{s^2}
\int_{\substack{r_1,r_2>0\\r_1+r_2<s}}
\exp\{-Q(r)\}\prod_{i=1}^3 A(r_i)\,dr_1dr_2.
\tag{2}
\]

Let \(W(r)=Q(r)+\sum_i B(r_i)\). Whenever its Hessian is positive
definite, the multivariate Brascamp-Lieb marginal bound yields

\[
B''(s)\ge
\mathbb E_s\left[
\min_{\sum_i v_i=1}v^\mathsf T D^2W(r)v
\right]-\frac2{s^2},
\tag{3}
\]

where \(\mathbb E_s\) is integration over the plane \(\sum r_i=s\)
with density proportional to \(e^{-W(r)}\).
In coordinates \((r_1,r_2,s)\), the quantity in brackets is the Schur
complement of the tangential Hessian. Differentiating the negative
logarithm of the marginal produces the expected normal second
derivative minus a variance; Brascamp-Lieb bounds that variance by the
expected tangential inverse-Hessian quadratic form, giving (3).
The factor \(s^{-2}\) in (2) accounts for \(-2/s^2\).

Endpoint justification can be made by replacing \(B(r)\) with
\(B(r)+\varepsilon/r\) in the integral, applying the smooth marginal
inequality and sending \(\varepsilon\downarrow0\).
For fixed \(s>0\), localize the simplex with a smooth partition into
regions where one coordinate exceeds \(s/4\). Use that coordinate as
the dependent coordinate before differentiating the integral.
Derivatives then act on factors bounded away from zero, or on the smooth
partition. The remaining factors and their regularizations are bounded
by an integrable majorant. Thus the marginal and its first two
derivatives converge, while the Schur-complement lower bounds below
hold uniformly in \(\varepsilon\).

### Hessian bounds

Write \(h=29/20\). At a hypothetical first contact with
\[
B''(s)=h/s+2/s^2
\]
beyond 512, all smaller arguments satisfy

\[
B''(r)\ge h/r,\qquad
B''(r)\ge\frac h{r-\delta}\quad(r\ge64),\qquad
\delta=\frac2{h+2/64}=\frac{320}{237}.
\tag{4}
\]

The second inequality follows from \(B''(r)\ge h/r+2/r^2\).
For \(d=r/s\) and \(v=d+w\) with \(\sum_iw_i=0\), homogeneity gives

\[
v^\mathsf TD^2Q(r)v=s^{-1}D^2q(d)[w,w],
\qquad D^2Q(r)r=0.
\]

The inequality \(D^2q[w,w]\ge-\|w\|_1^2\) and
\(\sum w_i^2/d_i\ge\|w\|_1^2\) show

\[
v^\mathsf T\left[D^2Q(r)+\operatorname{diag}(h/r_i)\right]v
\ge\frac hs+\frac{h-1}{s}\sum_i\frac{w_i^2}{d_i}.
\tag{5}
\]

This also proves positive definiteness on the full space.
In particular the Schur complement is always at least \(h/s\).

On the event \(E=\{\min_i d_i\ge1/8\}\), every \(r_i\ge64\)
when \(s\ge512\). Equations (4)-(5) imply

\[
\begin{aligned}
v^\mathsf TD^2W(r)v
&\ge \frac hs+\frac{h-1}{s}T
+\frac{h\delta}{s^2}\sum_i(1+w_i/d_i)^2\\
&\ge \frac hs+\frac{3h\delta}{s^2}
+\frac{h-1}{s}T-\frac{2h\delta}{s^2}\sqrt{24T}\\
&\ge \frac hs+\frac{3h\delta}{s^2}
-\frac C{s^3},
\end{aligned}
\tag{6}
\]

where \(T=\sum_iw_i^2/d_i\) and

\[
C=\frac{24h^2\delta^2}{h-1}
=204.4268784086121051\ldots .
\tag{7}
\]

### The tilted split stays away from the faces

The potential for \(d\) on the simplex is
\[
W_s(d)=s q(d)+\sum_iB(sd_i).
\]
Its tangent Hessian is at least
\[
s(h-1)\|w\|_1^2\ge2s(h-1)\|w\|_2^2.
\tag{8}
\]
The unique minimizer \(d^{(s)}\) of \(W_s\) has every coordinate
strictly larger than \(6/25=.24\). Here is an elementary check.

Let \(m=6/25\). Since \(B''(r)\ge h/r\), for \(u\ge v>0\),
\[
B'(su)-B'(sv)\ge h\log(u/v).
\tag{9}
\]
Minimize \(W_s\) on the smaller triangle \(\{d_i\ge m\}\).
At each point on its boundary one can transfer positive mass from a
larger coordinate to a coordinate equal to \(m\) and strictly decrease
the potential:

* If \(d_1=m\), transfer from coordinate 2 when \(d_2>m\), since
  \(q_1-q_2=-(1-d_3)<0\). At the remaining corner
  \((m,m,1-2m)\), transfer from coordinate 3; the gradient difference
  is at most \(8/25-h\log(13/6)<0\).
* If \(d_2=m\) and \(d_3>m\), transfer from coordinate 3.
  With \(u=d_3\), the gradient difference divided by \(s\) is at most
  \[
  3u-\frac{19}{25}-h\log(u/m),\qquad m\le u\le13/25.
  \]
  This function is convex, and its two endpoint values
  \(-1/25\) and \(4/5-h\log(13/6)\) are negative.
  At the remaining corner transfer from coordinate 1, giving
  \(19/25-h\log(13/6)<0\).
* If \(d_3=m\) and \(d_1\le12/25\), transfer from coordinate 2:
  the bound is \(d_1-12/25-h\log(d_2/m)<0\).
  If \(d_1\ge12/25\), transfer from coordinate 1. The bound
  \(7/25+d_1-h\log(d_1/m)\) is convex on
  \([12/25,13/25]\), with negative endpoint values
  \(19/25-h\log2\) and \(4/5-h\log(13/6)\).

Thus the constrained minimizer is interior, hence is also the unique
unconstrained minimizer.

For a density on a convex two-dimensional region whose potential has
Hessian at least \(\lambda I\) and an interior minimizer, its distance
from that minimizer is stochastically bounded by the radius of a
two-dimensional centered Gaussian with covariance \(\lambda^{-1}I\).
To see this, condition on each radial direction: the ratio of the radial
density to \(r e^{-\lambda r^2/2}\) is decreasing by strong convexity,
and truncation at the boundary only improves the domination.
Mix over the directions. Therefore (8) gives

\[
\mathbb P_s(E^c)
\le \exp\left[-s(h-1)\left(\frac6{25}-\frac18\right)^2\right]
=e^{-4761s/800000}.
\tag{10}
\]

### Closing first contact

Use the unconditional \(h/s\) bound and the improvement (6) on \(E\)
in (3). For \(s\ge512\),

\[
B''(s)\ge\frac hs+
\frac{(1-e^{-4761s/800000})(3h\delta-C/s)-2}{s^2}.
\tag{11}
\]

The numerator in (11) is increasing for \(s\ge512\). At 512 it is
strictly greater than \(3.21412\), and in particular greater than 2.
This contradicts first contact with \(h/s+2/s^2\), proving the
conditional continuation.

The companion variance_continuation_constants.py certifies the
arithmetic inequalities used above.

## Status and exploratory checks

The bounds (1) are finite premises. Floating-point deterministic
quadrature and transform iteration give, for example,

| \(s\) | numerical \(sV(s)\) |
|---:|---:|
| 16 | 0.3776313 |
| 32 | 0.3918302 |
| 64 | 0.3992251 |
| 128 | 0.4030306 |
| 256 | 0.4049633 |
| 512 | 0.4059078 |

These values were obtained with 48 by 48 Gaussian quadrature and six-point
interpolation, on a grid of spacing 1/16 through 512. The minimum sampled
margin in the second premise is approximately .01952 in the quantity
\(.45-2/s-sV(s)\). They are evidence that the finite premises have generous
margins, not rigorous enclosures. A complete use of the lemma needs a
certified finite transform computation through 512.

Even after that computation, (11) alone controls only tilted variance.
Log-concavity still needs a lower bound for the centered second Fourier
moment, or an equivalent derivative-controlled density inversion.
