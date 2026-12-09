---
title: "Dual-Pivot Quicksort: Sharp Tail Results and a Variance Continuation"
date: "8 December 2026"
---

The left- and right-tail theorems in Parts I and II are proved. Part III is a proved implication from explicitly stated finite variance inequalities; those finite premises have not been certified. Global log-concavity and unimodality of the dual-pivot limiting density remain unresolved in this work. The companion archive contains the two scalar certificates and exploratory code, labeled separately. Equation labels are local to each part.

\clearpage

# I. A sharp double-logarithmic left-tail theorem


Research calculation, 8 December 2026. This note proves a sharp double-logarithmic
left-tail result for the Yaroslavskiy dual-pivot Quicksort comparison-count
limit. It does **not** prove log-concavity, unimodality, a density asymptotic,
or a differentiated saddle-point expansion. No priority claim is made.

### 1. Model and result

Let \(D=(D_1,D_2,D_3)\) have the uniform Dirichlet law on the simplex
\(\Delta=\{d_i\ge0:\sum d_i=1\}\). Write

\[
q(d)=1+(d_1+d_2)(d_2+2d_3),\qquad
H(d)=-\sum_i d_i\log d_i,\qquad a=\frac{19}{10}.
\]

Let \(X\) be the centered finite-variance solution of

\[
X\stackrel d=\sum_{i=1}^3D_iX_i+b(D),\qquad b=q-aH,
\tag{1}
\]

with independent copies on the right. This is the comparison-count limit
in Wild, Nebel and Neininger, *Average Case and Distributional Analysis of
Dual-Pivot Quicksort*, arXiv:1304.0988.

Define

\[
h_*=\min_{d\in\Delta:H(d)>0}\frac{q(d)}{H(d)},\qquad
c_*=a-h_*.
\tag{2}
\]

**Theorem.** The minimum in (2) is attained at a unique interior point,
\(0<c_*<a-1\), and

\[
\log \mathbb E e^{-sX}=c_*s\log s+O(s),
\tag{3}
\]

\[
\log[-\log\mathbb P(X\le-x)]=\frac{x}{c_*}+O(1).
\tag{4}
\]

An Arb computation using a global analytic lower bound certifies

\[
1.493095372252<h_*<1.493095372253,
\tag{5}
\]

and therefore

\[
0.406904627747<c_*<0.406904627748.
\tag{6}
\]

The exponent in (4) is approximately \(2.45757834099\). The minimizing
split is approximately \((0.42884607,0.26877312,0.30238080)\); these
coordinates are an exploratory approximation, while (5) is certified.

### 2. Centering, construction and all exponential moments

Dirichlet moments give

\[
\mathbb E q(D)=\frac{19}{12},\qquad
\mathbb EH(D)=\frac56,\qquad
\mathbb E\sum_iD_i^2=\frac12.
\]

Thus \(\mathbb Eb(D)=0\). Also \(1\le q(d)\le2\) and
\(0\le H(d)\le\log3\), so \(b\) is bounded.

For completeness, the elementary moment argument used below works for any
centered bounded toll and conservative split vector with no unit weight.
Construct a tree of independent split vectors. Let \(L_v\) be the mass at
vertex \(v\), obtained by multiplying edge weights along its ancestral
path, and put

\[
X^{[n]}=\sum_{|v|<n}L_v b(D_v).
\]

The level sums are orthogonal martingale differences. Their variances are
\(\mathbb Eb(D)^2\,2^{-j}\) at level \(j\), so \(X^{[n]}\) converges in
mean square to a centered solution of (1). The usual mean-square
contraction identifies it with the unique centered finite-variance
solution.

Fix \(R>0\), set \(V=1-\sum_iD_i^2\), and note that \(V>0\) almost surely
and \(\mathbb EV=1/2\). There exists \(K>0\) such that

\[
\mathbb E\exp\{r b(D)-K r^2V\}\le1
\qquad(-R\le r\le R).
\tag{7}
\]

To see this, first choose \(K_0>\mathbb Eb(D)^2/(2\mathbb EV)\).
For this fixed \(K_0\), expansion at zero, using \(\mathbb Eb=0\), gives

\[
\mathbb E e^{r b-K_0r^2V}
=1+r^2\left(\frac{\mathbb Eb^2}{2}-K_0\mathbb EV\right)+O(|r|^3)
\le1
\]

on a neighborhood \(|r|\le\delta\). Increasing \(K_0\) only decreases
the expression. On \(\delta\le|r|\le R\), uniformly,

\[
\mathbb E e^{r b-Kr^2V}
\le e^{R\|b\|_\infty}\mathbb E e^{-K\delta^2V}\longrightarrow0
\]

as \(K\to\infty\), by dominated convergence. This proves (7).

Inducting on the depth in the transform recursion and using (7) gives

\[
\mathbb E e^{rX^{[n]}}\le e^{Kr^2}\qquad(|r|\le R,\ n\ge0).
\]

Take an almost surely convergent subsequence of the mean-square
convergence and apply Fatou. Thus \(M(r)=\mathbb Ee^{rX}<\infty\) for
every real \(r\). In particular \(M\) is continuous, its recursion holds
with finite quantities, and

\[
k(s):=\log M(-s)\ge0,\qquad k(s)=O(s^2)\quad(s\downarrow0).
\tag{8}
\]

### 3. The variational problem

On the simplex, use \(d_2=1-d_1-d_3\) to rewrite

\[
q(d)=2-d_1+d_1d_3-d_3^2.
\]

For any tangent vector \(w\), meaning \(\sum_iw_i=0\),

\[
D^2q(d)[w,w]=2w_3(w_1-w_3)\ge-\|w\|_1^2.
\tag{9}
\]

Indeed \(2|w_3|\le\|w\|_1\) and \(|w_1-w_3|\le\|w\|_1\).
Cauchy-Schwarz gives

\[
\sum_i\frac{w_i^2}{d_i}\ge\left(\sum_i|w_i|\right)^2,
\]

so for \(h>1\),

\[
D^2(q-hH)(d)[w,w]
\ge(h-1)\|w\|_1^2.
\tag{10}
\]

In particular \(G=q-H\) is convex on the closed simplex. Its supporting
plane at \(u=(1/3,1/3,1/3)\) gives

\[
G(d)\ge \frac53-\log3+\frac{d_2-d_1}{3}
\ge\frac43-\log3>0.
\tag{11}
\]

Because \(q\ge1\), the ratio \(q/H\) diverges near the vertices.
It attains its minimum on the rest of the compact simplex. Equation
(11), with \(H\le\log3\), shows \(h_*>1\), while

\[
h_*\le\frac{q(u)}{H(u)}=\frac5{3\log3}<\frac{19}{10}.
\tag{12}
\]

At \(h=h_*\), \(q-hH\) has minimum zero. A point in the relative boundary
cannot minimize this function: moving a small distance into a missing
coordinate contributes \(h\varepsilon\log\varepsilon\), whereas the
other changes are \(O(\varepsilon)\), so the function decreases.
The minimum is consequently interior. Strict convexity (10) makes it
unique.

### 4. Transform comparison

For a positive function \(f:[0,\infty)\to(0,\infty)\), define

\[
(\mathcal Tf)(s)
=\mathbb E\left[e^{-s b(D)}\prod_{i=1}^3f(sD_i)\right].
\]

The true transform \(m(s)=M(-s)\) satisfies \(\mathcal Tm=m\).
The conservation identity \(\sum_iD_i=1\) gives, for any real \(C,E\),

\[
f(s)=\exp\{c\,s\log s+Cs+E\}
\quad\Longrightarrow\quad
\frac{\mathcal Tf(s)}{f(s)}
=e^{2E}\mathbb E
\exp\{-s[q(D)-(a-c)H(D)]\}.
\tag{13}
\]

Here \(s\log s=0\) at zero. Notice that \(C\) cancels from (13).
This allows the large-\(s\) comparison and the compact initial interval
to be handled independently.

#### Upper bound at the exact coefficient

Set \(c=c_*\) and \(r_*=q-h_*H\). By Section 3, \(r_*\ge0\) and
its zero set consists of the single interior minimizer \(d_*\).
Consequently
\[
\mathbb E e^{-s r_*(D)}\longrightarrow0
\]
by dominated convergence, because the Dirichlet law has no atom at
\(d_*\).

First fix \(E>0\). Next choose \(S\) sufficiently large that
\(e^{2E}\mathbb E e^{-s r_*(D)}<1\) for \(s\ge S\).
Finally choose \(C\) sufficiently large that

\[
m(s)<f(s)=e^{c s\log s+Cs+E}\qquad(0\le s\le S).
\tag{14}
\]

Such a \(C\) exists: \(f(0)=e^E>m(0)=1\), and
\([k(s)-cs\log s-E]/s\to-\infty\) as \(s\downarrow0\).

Equation (13) shows \(\mathcal Tf<f\) for \(s\ge S\).
If (14) failed later, continuity would give a first point \(s_0>S\)
where \(m(s_0)=f(s_0)\). Almost surely all \(s_0D_i<s_0\), so the
earlier strict inequality and positivity imply

\[
m(s_0)=\mathcal Tm(s_0)
\le\mathcal Tf(s_0)<f(s_0),
\]

a contradiction. Therefore

\[
k(s)\le c s\log s+Cs+E\qquad(s\ge0).
\tag{15}
\]

#### Lower bound at the exact coefficient

Keep \(c=c_*\), and use the additional factor \(1+s\):

\[
f(s)=e^{c s\log s-Cs-E}(1+s).
\]

Its transform ratio is exactly

\[
\frac{\mathcal Tf(s)}{f(s)}
=e^{-2E}\mathbb E\left[
e^{-s r_*(D)}
\frac{\prod_i(1+sD_i)}{1+s}
\right].
\tag{16a}
\]

There is a fixed interior neighborhood of \(d_*\) on which every
coordinate is at least \(\eta>0\) and
\[
0\le r_*(d)\le L\|d-d_*\|_2^2.
\]
This follows from Taylor's theorem: \(r_*\) is smooth there and its
tangent gradient vanishes at the minimizer. Restrict the expectation
in (16a) to a disk in the simplex of radius \(\rho/\sqrt{s}\)
centered at \(d_*\). For large \(s\), the disk lies in that neighborhood,
has Dirichlet probability \(c_0/s\), and has \(sr_*\le L\rho^2\).
Also
\[
\frac{\prod_i(1+sD_i)}{1+s}\ge c_1s^2
\]
there, with fixed \(c_1>0\). Thus the ratio in (16a) is at least
\(c_2 e^{-2E}s\), with \(c_2>0\).

First fix \(E>0\), then choose \(S\) so this lower bound is greater
than one for \(s\ge S\). Finally choose \(C\) sufficiently large
that \(f(s)<m(s)\) on \([0,S]\). The choice exists because
\(f(0)=e^{-E}<1\) and the ratio needed to choose \(C\) tends to
\(-\infty\) at zero. A first point of contact contradicts
\(\mathcal Tm=m\), exactly as above with the inequalities reversed.
Therefore

\[
k(s)\ge c_*s\log s-Cs-E+\log(1+s)\qquad(s\ge0).
\tag{16}
\]

Combining (15) at \(c=c_*\) with (16) proves (3).
By increasing constants if necessary, we have the convenient common bound
\[
c_*s\log s-Cs-E\le k(s)\le c_*s\log s+Cs+E
\qquad(s\ge0).
\tag{16b}
\]

### 5. From the transform to the tail

Put \(Y=-X\).

Write \(c=c_*\). By (16b), Chernoff's inequality evaluated at
\(s=\exp((x-C)/c-1)\) yields

\[
\mathbb P(Y\ge x)
\le\exp\left\{-c\exp\left(\frac{x-C}{c}-1\right)+E\right\}.
\]

Consequently

\[
\log[-\log\mathbb P(Y\ge x)]\ge x/c-O(1).
\tag{17}
\]

For the reverse direction set \(s=e^{(x+C+1)/c}\).
The lower bound in (16b) gives
\[
\frac{k(s)-\log2}{s}>x
\]
for all sufficiently large \(x\). Paley-Zygmund applied to
\(W=e^{sY}\) gives

\[
\begin{aligned}
\mathbb P(Y\ge x)
&\ge
\mathbb P\left(Y\ge\frac{k(s)-\log2}{s}\right)\\
&\ge\frac14\exp\{2k(s)-k(2s)\}.
\end{aligned}
\tag{18}
\]

The leading terms cancel in the difference of transforms:
\[
k(2s)-2k(s)\le(2c\log2+4C)s+3E
\]
by (16b). Thus (18) implies

\[
\log[-\log\mathbb P(Y\ge x)]
\le\log s+O(1)=x/c+O(1).
\tag{19}
\]

Together (17) and (19) prove (4).

### 6. The finite numerical certificate

Set the exact rational anchor

\[
p=(42884607,26877312,30238081)/10^8.
\]

Let \(G=q-H\), \(g=\nabla G(p)\) in ambient coordinates, and
\(C=G(p)-p\cdot g\). Convexity gives \(G(d)\ge C+g\cdot d\).
For any \(h>1\), the exact entropy minimization formula then gives

\[
\begin{aligned}
\min_{d\in\Delta}[q(d)-hH(d)]
&\ge C+
\min_{d\in\Delta}\left[g\cdot d+(h-1)\sum_i d_i\log d_i\right]\\
&=C-(h-1)\log\sum_i e^{-g_i/(h-1)}.
\end{aligned}
\tag{20}
\]

The companion script variational_certificate.py, using 160-bit
Arb balls through python-flint 0.9.0, verifies that the right side
of (20) at \(h=1.493095372252\) lies in

\[
[1.573028662589850469805528424948475\cdot10^{-13}
\ \pm4.80\cdot10^{-47}],
\]

which is positive. Hence \(h_*>1.493095372252\).
It also certifies

\[
q(p)/H(p)
\in[1.4930953722521737793507663109032985313094079056
\ \pm3.88\cdot10^{-47}]
<1.493095372253.
\]

Both inequalities are enforced with assertions, and together prove (5).
The certificate does not use a numerical optimizer as a premise.

### 7. What remains for log-concavity

The transform comparison proves the \(s\log s\) scale with an \(O(s)\) remainder.
It gives no asymptotic for \(k''(s)\), and differentiating the
remainder in (3) is not justified. Likewise, (4) concerns the
distribution tail rather than \(f,f',f''\).

The fixed-tilt approach to log-concavity would still require:

1. Quantitative negative-tilt control of at least the variance and the
   higher tilted cumulants, with a derivative-controlled inversion
   remainder.
2. A positive-tilt endpoint analysis for the dominant vertex
   \((0,1,0)\), again strong enough for density curvature.
3. Certified compact-region intervals for \(f,f',f''\), with Fourier
   truncation, quadrature, interpolation and fixed-point errors included.

Exploratory Fourier inversion is consistent with strict log-concavity
where the density is numerically resolvable. That calculation supplies
no global theorem.

### References

* S. Wild, M. E. Nebel and R. Neininger, *Average Case and Distributional
  Analysis of Dual-Pivot Quicksort*, ACM Transactions on Algorithms 11(3)
  (2015), Article 22. https://arxiv.org/abs/1304.0988
* K. Leckey, *On Densities for Solutions to Stochastic Fixed Point
  Equations*. https://arxiv.org/abs/1604.05787


\clearpage

# II. A two-term right-tail theorem


Research calculation, 8 December 2026. This note proves a distribution-tail
estimate for the Yaroslavskiy dual-pivot Quicksort comparison-count limit.
It does **not** prove density log-concavity or a differentiated saddle-point
expansion. No priority claim is made.

Use the model and normalization of dual-pivot-left-tail.md:

\[
X\stackrel d=\sum_{i=1}^3D_iX_i+b(D),\qquad
D\sim\operatorname{Dirichlet}(1,1,1),
\]

\[
b(d)=q(d)-aH(d),\quad
q(d)=1+(d_1+d_2)(d_2+2d_3),\quad
a=19/10,\quad H(d)=-\sum_i d_i\log d_i.
\]

The solution is centered. Its moment generating function exists for every
real argument, as proved in Section 2 of the companion left-tail note.

### Theorem

As \(x\to\infty\),

\[
\boxed{
-\log\mathbb P(X\ge x)
=x\log x+x\log\log x+O(x).
}
\tag{1}
\]

Consequently, for \(K(t)=\log\mathbb Ee^{tX}\),

\[
K(t)\asymp e^t/t\qquad(t\to\infty).
\tag{2}
\]

Equation (2) does not identify the constant in an equivalent, and neither
(1) nor (2) can be differentiated to obtain curvature estimates.

### 1. A conservative-split loss

Define

\[
J(t)=\frac{e^t}{1+t}-1,\qquad t\ge0.
\]

Then

\[
J(0)=J'(0)=0,\quad
J'(t)=\frac{t e^t}{(1+t)^2},\quad
J''(t)=\frac{(1+t^2)e^t}{(1+t)^3}>0.
\tag{3}
\]

For \(d\in\Delta_3\), put \(\varepsilon=1-\max_i d_i\), so
\(0\le\varepsilon\le2/3\). Convexity and \(J(0)=0\) imply

\[
\sum_iJ(td_i)
\le J(t(1-\varepsilon))+J(t\varepsilon).
\]

We claim that for every \(t\ge6\),

\[
J(t)-\sum_iJ(td_i)
\ge\frac14 e^t\min(\varepsilon,1/t).
\tag{4}
\]

For \(0\le\varepsilon\le1/t\), convexity gives
\[
\begin{aligned}
J(t)-J(t(1-\varepsilon))-J(t\varepsilon)
&\ge t\varepsilon[J'(t-1)-J(1)]\\
&\ge \frac14e^t\varepsilon.
\end{aligned}
\]
The last step follows from
\[
\frac{t[J'(t-1)-J(1)]}{e^t}
=e^{-1}(1-1/t)-te^{-t}(e/2-1)>\frac14,\qquad t\ge6.
\]
Indeed the first term increases, the positive subtracted term decreases,
and the inequality holds at 6.

For \(\varepsilon\in[1/t,2/3]\), the function
\[
u\longmapsto J(t)-J(tu)-J(t(1-u))
\]
is concave and symmetric about \(1/2\). It increases on \([0,1/2]\).
Its minimum on \([1/t,2/3]\) is therefore its value at \(1/t\):
the other endpoint has the value at \(1/3\), and \(1/t\le1/3\).
The preceding bound gives at least \(e^t/(4t)\). This proves (4).

### 2. An upper bound for the positive transform

Let \(\mathcal T\) be the positive-transform operator
\[
(\mathcal Tf)(t)
=\mathbb E\left[e^{t b(D)}\prod_i f(tD_i)\right].
\]
For \(f_C(t)=e^{CJ(t)}\), use \(b\le2\) and (4) to get
\[
\frac{\mathcal Tf_C(t)}{f_C(t)}
\le e^{2t}\mathbb E
\exp\left\{-\frac C4 e^t\min(\varepsilon,1/t)\right\}.
\tag{5}
\]

For \(0\le u\le1/2\), the three events \(D_i>1-u\) are disjoint
apart from null boundaries, and each has probability \(u^2\).
Thus
\[
\mathbb P(\varepsilon\le u)=3u^2
\]
and its density on this interval is \(6u\).
Since \(1/t\le1/6\) in (5),

\[
\begin{aligned}
\frac{\mathcal Tf_C(t)}{f_C(t)}
&\le e^{2t}
\left[
\int_0^{1/t}6u e^{-Ce^tu/4}\,du
+e^{-Ce^t/(4t)}
\right]\\
&\le\frac{96}{C^2}+
\exp\left\{2t-\frac{Ce^t}{4t}\right\}.
\end{aligned}
\tag{6}
\]

For \(C\ge20\) and \(t\ge6\), the right side is strictly below one.
For example its first term is at most \(6/25=.24\), while the exponent
in the second term is decreasing on \([6,\infty)\) and is less than
\(-300\) at 6.

Choose \(C\ge20\) still larger, if necessary, so
\[
K(t)<CJ(t)\qquad(0<t\le6).
\tag{7}
\]
This is possible because \(J(t)>0\) for \(t>0\), \(K\) is finite and
continuous, and \(K(t)/J(t)\to\operatorname{Var}(X)\) at zero.
Both transforms equal one at zero.

At a hypothetical first equality after 6, all child arguments are
strictly smaller almost surely. The transform equation, (6), and (7)
then give
\[
M(t)=\mathcal TM(t)\le\mathcal Tf_C(t)<f_C(t),
\]
a contradiction. Consequently

\[
K(t)\le CJ(t)\le C e^t/(1+t)\qquad(t\ge0).
\tag{8}
\]

Take
\[
t=\log x+\log\log x-\log(2C).
\]
For all sufficiently large \(x\), (8) is at most \(x\), because
\(e^t=x\log x/(2C)\) and \(1+t\sim\log x\).
Chernoff's inequality gives
\[
-\log\mathbb P(X\ge x)
\ge x\log x+x\log\log x-O(x).
\tag{9}
\]

### 3. A favorable spine

Choose a constant \(B>0\) such that
\[
p=\mathbb P(X\ge-B)>0.
\]
For large \(x\), set
\[
\varepsilon=\frac1{x\log x},\qquad
n=\left\lceil\frac x2+\frac{x}{4\log x}\right\rceil.
\tag{10}
\]

Expand the fixed-point equation along child 2 for \(n\) generations.
Let \(D^{(j)}\), \(0\le j<n\), be the independent splits on this spine
and \(L_0=1\), \(L_{j+1}=L_jD^{(j)}_2\).
The exact expansion is

\[
X\stackrel d=
\sum_{j=0}^{n-1}L_j b(D^{(j)})
+\sum_{j=0}^{n-1}L_j
\left(D^{(j)}_1X_{j,1}+D^{(j)}_3X_{j,3}\right)
+L_nX_n.
\tag{11}
\]

All \(2n+1\) variables at the leaves are independent copies of \(X\),
independent of the splits. Impose

\[
D^{(j)}_2\ge1-\varepsilon\quad(0\le j<n),\qquad
X_{j,1},X_{j,3},X_n\ge-B.
\tag{12}
\]

The probability of (12) is exactly
\[
\varepsilon^{2n}p^{2n+1},
\tag{13}
\]
because \(D_2\sim\operatorname{Beta}(1,2)\).

Here is the toll bound on this event. If
\(\eta=d_1+d_3\le\varepsilon\), then
\[
q(d)=2-d_1+d_1d_3-d_3^2\ge2-\varepsilon-\varepsilon^2.
\]
Also, distributing the mass \(\eta\) equally between coordinates 1 and 3
maximizes its entropy, so
\[
H(d)\le-(1-\eta)\log(1-\eta)-\eta\log(\eta/2)
\le \varepsilon\log(2e/\varepsilon).
\]
For the last inequality, use
\(-(1-\eta)\log(1-\eta)\le\eta\) and the monotonicity of
\(\eta\log(2e/\eta)\) for the small values considered here.
Thus
\[
b(d)\ge2-\delta_x,\qquad
\delta_x=\varepsilon+\varepsilon^2+
a\varepsilon\log(2e/\varepsilon)=O(1/x).
\tag{14}
\]

Moreover \(L_j\ge(1-\varepsilon)^j\ge1-j\varepsilon\).
The sum of the coefficients of the side leaves and terminal leaf in
(11) is exactly one:

\[
\sum_{j=0}^{n-1}L_j(D^{(j)}_1+D^{(j)}_3)+L_n
=\sum_{j=0}^{n-1}(L_j-L_{j+1})+L_n=1.
\tag{15}
\]

Consequently, for all sufficiently large \(x\), the value in (11) on
(12) is at least

\[
\begin{aligned}
(2-\delta_x)\sum_{j=0}^{n-1}L_j-B
&\ge 2n-n\delta_x-\varepsilon n(n-1)-B\\
&=x+\frac{x}{4\log x}
+O\left(\frac{x}{(\log x)^2}\right)-O(1)\\
&>x.
\end{aligned}
\tag{16}
\]

It follows from (13) that
\[
\begin{aligned}
-\log\mathbb P(X\ge x)
&\le2n(\log x+\log\log x)-(2n+1)\log p\\
&=x\log x+x\log\log x+O(x).
\end{aligned}
\tag{17}
\]

Together (9) and (17) prove (1).

### 4. Transform order

The upper half of (2) is (8).
From (17), for some fixed \(C_1\) and all large \(x\),
\[
\mathbb P(X\ge x)
\ge\exp\{-x\log x-x\log\log x-C_1x\}.
\]
Choose \(\delta=e^{-C_1-2}\) and \(x=\delta e^t/t\).
Then
\[
\log x+\log\log x=t+\log\delta+o(1),
\]
so
\[
K(t)\ge tx+\log\mathbb P(X\ge x)\ge x
\]
for all sufficiently large \(t\). This proves the lower half of (2).

### What remains for a curvature theorem

The proof identifies the correct exponential scale of \(K(t)\) and two
terms of the logarithm of the right-tail probability. It does not give
\(K''(t)\) asymptotics, a local central limit theorem under large tilts,
or an error estimate for \(f,f',f''\) after inversion.

In particular it does not justify the tempting formal equivalent
\[
K'(t)+a\log t+a\sim\sqrt2\,e^t/t.
\]
That equivalent comes from a local endpoint balance in the transformed
integral equation and still requires proof, together with the complex
estimates needed to infer log-concavity.


\clearpage

# III. A conditional variance continuation


Research calculation, 8 December 2026. The analytic implication below
reduces a useful global negative-tilt variance bound to finite premises.
The premises have been checked numerically, but are **not yet certified**.
This note does not establish density log-concavity.

Use the notation of dual-pivot-left-tail.md and put

\[
k(s)=\log\mathbb Ee^{-sX},\quad V(s)=k''(s),\quad
B(s)=\frac{19}{10}s\log s-k(s),\quad A(s)=e^{-B(s)}.
\]

### Conditional continuation

If the following inequalities hold:

\[
sV(s)<\frac9{20}\quad(0<s\le512),
\qquad
sV(s)<\frac9{20}-\frac2s\quad(64\le s\le512),
\tag{1}
\]

then the second inequality holds for all \(s\ge64\).

#### Exact integral and Brascamp-Lieb estimate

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

#### Hessian bounds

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

#### The tilted split stays away from the faces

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

#### Closing first contact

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

### Status and exploratory checks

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
