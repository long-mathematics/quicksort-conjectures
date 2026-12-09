# Dual-pivot Quicksort: a variational left-tail exponent

Research calculation, 8 December 2026. This note proves a sharp double-logarithmic
left-tail result for the Yaroslavskiy dual-pivot Quicksort comparison-count
limit. It does **not** prove log-concavity, unimodality, a density asymptotic,
or a differentiated saddle-point expansion. No priority claim is made.

## 1. Model and result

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

## 2. Centering, construction and all exponential moments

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

## 3. The variational problem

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

## 4. Transform comparison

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

### Upper bound at the exact coefficient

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

### Lower bound at the exact coefficient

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

## 5. From the transform to the tail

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

## 6. The finite numerical certificate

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

## 7. What remains for log-concavity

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

## References

* S. Wild, M. E. Nebel and R. Neininger, *Average Case and Distributional
  Analysis of Dual-Pivot Quicksort*, ACM Transactions on Algorithms 11(3)
  (2015), Article 22. https://arxiv.org/abs/1304.0988
* K. Leckey, *On Densities for Solutions to Stochastic Fixed Point
  Equations*. https://arxiv.org/abs/1604.05787
