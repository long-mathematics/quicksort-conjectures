# Dual-pivot Quicksort: two logarithmic terms in the right tail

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

## Theorem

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

## 1. A conservative-split loss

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

## 2. An upper bound for the positive transform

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

## 3. A favorable spine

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

## 4. Transform order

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

## What remains for a curvature theorem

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
