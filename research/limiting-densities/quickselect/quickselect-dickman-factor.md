# An independent Dickman factor for every QuickQuant limit

## Status and notation

Research draft, 8 December 2026. This note proves the sharp uniform density bound conjectured by Fill and Hung, by an exact probabilistic decomposition. It requires no numerical certification. The appendix gives a separate obstruction to global log-concavity for a range of quantiles; the unimodality question remains separate.

Write

\[
J(t)=\sum_{n\geq1}\Delta_n(t),\qquad 0\leq t\leq1,
\]

where \(\Delta_n(t)\) is the length of the interval retained after the \(n\)-th uniform pivot in QuickQuant. The normalized total comparison limit is \(Z(t)=1+J(t)\). Let \(f_t\) denote the continuous density of \(J(t)\) for \(0<t<1\). At \(t=0,1\), use the right-continuous Dickman density.

**Theorem.** Let \(D\) have the ordinary Dickman distribution. For every \(t\in[0,1]\), there is a probability law \(\nu_t\) on \([0,\infty)\) such that

\[
\boxed{J(t)\ \stackrel d=\ D+V_t,\qquad D\perp V_t,\qquad V_t\sim\nu_t.}
\]

The family \(\nu_t\) is weakly continuous, and \(\nu_0=\nu_1=\delta_0\). Consequently,

\[
\boxed{f_t(x)\leq e^{-\gamma}\quad(0\leq t\leq1,\ x\in\mathbb R).}
\]

The constant is optimal even if the quantiles are restricted to \(0<t<1\). More strongly, for every \(h>0\),

\[
\sup_{a\in\mathbb R}\Pr\{J(t)\in[a,a+h]\}\leq\Pr\{D\in[0,h]\}.
\]

For every interior quantile \(t\), the residual law \(\nu_t\) is atomless, and

\[
f_t(x)=e^{-\gamma}\nu_t([0,x]),\qquad 0\leq x\leq1.
\]

In particular, every QuickQuant density is nondecreasing on \([0,1]\).

## 1. A uniform target produces independent beta shrinkages and fair side bits

Take a target \(T\) uniform on \((0,1)\), independently of the pivot process. At the first pivot \(U\), write \(B=0\) if the left interval is retained and \(B=1\) if the right interval is retained. Let \(V\) be the retained length and let \(T'\) be the rescaled target in that interval. Thus

\[
(V,T')=
\begin{cases}
(U,T/U),&T<U,\\
(1-U,(T-U)/(1-U)),&T>U.
\end{cases}
\]

For either \(b\in\{0,1\}\), the change of variables from \((U,T)\) to \((V,T')\) has Jacobian \(v\), so

\[
\Pr\{B=b,V\in dv,T'\in dw\}=v\,dv\,dw.
\]

Therefore \(B\) is fair, \(V\) has density \(2v\) on \((0,1)\), and \(T'\) is uniform; these three variables are mutually independent. The future pivot innovations are also independent of them. Iterating gives independent pairs \((V_n,B_n)\), with \(V_n\sim\operatorname{Beta}(2,1)\), \(B_n\sim\operatorname{Bernoulli}(1/2)\), and the two sequences independent.

Put \(P_0=1\), \(P_n=\prod_{j=1}^n V_j\). The target and cost then have the joint representation

\[
T=\sum_{n\geq1}B_n(P_{n-1}-P_n),
\qquad
J(T)=\sum_{n\geq1}P_n.
\tag{1}
\]

Indeed, at each step \(T_{n-1}=(1-V_n)B_n+V_nT_n\). Iteration leaves a remainder \(P_nT_n\), which tends to zero because \(P_n\to0\) almost surely. The products \(P_n\) are exactly the successive retained interval lengths. Also \(\mathbb E\sum P_n=\sum(2/3)^n=2\), so the cost series is finite almost surely.

## 2. Poisson splitting isolates a factor independent of the target

Define \(S_0=0\), \(S_n=-\log P_n\). Since \(-\log V_n\) is exponential with rate \(2\), \(\{S_n:n\geq1\}\) is a rate-\(2\) Poisson point process on \((0,\infty)\). Define the piecewise constant bit process

\[
B(s)=B_n\quad\text{for }S_{n-1}\leq s<S_n.
\]

Equation (1) becomes

\[
T=\int_0^\infty e^{-s}B(s)\,ds,
\qquad
J(T)=\sum_{n\geq1}e^{-S_n}.
\tag{2}
\]

At the Poisson point \(S_n\), mark whether the bit changes:

\[
F_n=B_n\mathbin{\mathrm{xor}}B_{n+1}.
\]

The sequence \((F_n)\) consists of independent fair bits and is independent of \(B_1\). To check this explicitly, for every \(m\), the map

\[
(B_1,\ldots,B_{m+1})\longmapsto(B_1,F_1,\ldots,F_m)
\]

is a bijection of \(\{0,1\}^{m+1}\). It preserves the uniform product law. These marks are also independent of all Poisson times, since the original bit and shrinkage sequences are independent.

Independent thinning therefore splits the rate-\(2\) process into two independent rate-\(1\) processes: \(\Pi_{\mathrm{flip}}\), where \(F_n=1\), and \(\Pi_{\mathrm{stay}}\), where \(F_n=0\). Both are independent of the initial bit \(B_1\).

The path \(B(s)\), hence the target \(T\), is a function only of \(B_1\) and \(\Pi_{\mathrm{flip}}\): it flips at precisely the flip points. Set

\[
R=\sum_{s\in\Pi_{\mathrm{flip}}}e^{-s},\qquad
D=\sum_{s\in\Pi_{\mathrm{stay}}}e^{-s}.
\]

Then

\[
J(T)=D+R,
\qquad
D\perp(T,R).
\tag{3}
\]

Each of \(D\) and \(R\) marginally has the ordinary Dickman distribution. The independence of \(D\) from the *pair* \((T,R)\), rather than merely from either coordinate separately, is the decisive fact.

Disintegrating (3) with respect to the uniform target gives

\[
J(t)\stackrel d=D+V_t,\qquad D\perp V_t,
\tag{4}
\]

for Lebesgue-almost every \(t\in(0,1)\), where \(\nu_t\) is the conditional law of \(R\) given \(T=t\).

## 3. The decomposition holds at every quantile

Here is a self-contained continuity argument. Couple all targets using the same sequence of independent uniform pivot fractions. If the current rescaled target is \(u\), the expected retained fraction is

\[
\int_0^u(1-v)\,dv+\int_u^1v\,dv
=\frac12+u-u^2\leq\frac34.
\]

It follows that

\[
\mathbb E\Delta_n(t)\leq(3/4)^n,
\qquad
\sup_{t\in[0,1]}\mathbb E\left[J(t)-\sum_{n=1}^K\Delta_n(t)\right]
\leq3(3/4)^K.
\tag{5}
\]

For a fixed target \(t\), almost surely none of the first \(K\) pivot locations equals \(t\). Thus, if \(t_j\to t\), the first \(K\) branch decisions, and hence the first \(K\) retained lengths, agree with those for \(t\) for all sufficiently large \(j\). Their partial sums converge almost surely and in \(L^1\). Combining this with (5) shows

\[
J(t_j)\longrightarrow J(t)\quad\text{in }L^1.
\tag{6}
\]

This includes one-sided convergence at the endpoints. At either endpoint, every retained fraction is uniform, so \(J(0)\) and \(J(1)\) have the Dickman law.

For any fixed \(t\), choose good quantiles \(t_j\to t\) for which (4) holds. The residual laws are tight: since \(D,V_{t_j}\geq0\),

\[
\mathbb E V_{t_j}\leq\mathbb E J(t_j)\leq3.
\]

Every subsequential weak limit \(\nu\) satisfies

\[
\mathcal L(J(t))=\mathcal L(D)*\nu,
\]

by (6) and weak continuity of convolution. Such a law \(\nu\) is unique: its Laplace transform must be

\[
\int e^{-sv}\nu(dv)
=\frac{\mathbb E e^{-sJ(t)}}{\mathbb E e^{-sD}},\qquad s\geq0,
\]

and the denominator is strictly positive. This defines \(\nu_t\) at every quantile and proves its weak continuity. At the endpoints the quotient is identically one, so \(\nu_0=\nu_1=\delta_0\).

## 4. The Dickman density and its maximum

For completeness, the needed Dickman facts follow directly from the Poisson construction. Splitting off the first rate-\(1\) point gives

\[
D\stackrel d=U(1+D'),
\]

where \(U\) is uniform on \((0,1)\) and independent of \(D'\stackrel d=D\). Hence \(D\) has density

\[
d(x)=\mathbb E\left[\frac{\mathbf1\{0<x<1+D'\}}{1+D'}\right].
\]

For \(0<x\leq1\), this equals a constant \(c\); on \((0,\infty)\), it is nonincreasing and bounded above by \(c\).

The Poisson Laplace functional gives

\[
\mathbb E e^{-sD}
=\exp\left\{\int_0^1\frac{e^{-sy}-1}{y}\,dy\right\}.
\]

Using \(\int_0^s(1-e^{-u})\,du/u=\log s+\gamma+o(1)\),

\[
\lim_{s\to\infty}s\mathbb E e^{-sD}=e^{-\gamma}.
\]

Since \(d=c\) on \((0,1)\), the same limit is \(c\). Thus

\[
c=e^{-\gamma},\qquad \|d\|_\infty=e^{-\gamma}.
\]

The right-continuous version sets \(d(0)=c\), takes \(d(x)=0\) for \(x<0\), and is continuous for \(x>0\).

## 5. Density and concentration bounds; sharpness

From (4), a density of \(J(t)\) is

\[
g_t(x)=\int_{[0,\infty)}d(x-v)\,\nu_t(dv).
\]

Therefore \(g_t(x)\leq c=e^{-\gamma}\). For \(0<t<1\), Fill and Hung's continuous density \(f_t\) agrees with \(g_t\) almost everywhere. Continuity then gives the same bound at every \(x\). The endpoint Dickman densities satisfy it as well.

Because \(d\) is nonincreasing on its nonnegative support, its maximal probability in an interval of length \(h\) is attained by \([0,h]\). Conditioning on \(V_t\) gives

\[
\Pr\{J(t)\in[a,a+h]\}
\leq\Pr\{D\in[0,h]\},
\]

uniformly in \(a\), proving the stronger concentration statement.

To prove optimality over interior quantiles, suppose all \(f_t\), \(0<t<1\), were bounded by a constant \(C<c\). Choose \(0<a<b<1\). Then

\[
\Pr\{J(t)\in[a,b]\}\leq C(b-a).
\]

Let \(t\downarrow0\), use (6), and note that the Dickman law has no atoms at \(a,b\). The limit gives \(c(b-a)\leq C(b-a)\), a contradiction.

Finally, write

\[
d(x)=c\mathbf1\{x\geq0\}+q(x),
\]

where \(q\) is bounded and continuous. It follows that

\[
g_t(x)=c\nu_t([0,x])+(q*\nu_t)(x)
\]

is right-continuous and has a jump of size \(c\nu_t(\{x\})\) at any atom \(x\). Since \(g_t\) agrees almost everywhere with the continuous function \(f_t\), right continuity makes the agreement pointwise and forces all jumps to vanish. Thus \(\nu_t\) is atomless. For \(0\leq x\leq1\), the nonnegative support of \(\nu_t\) gives \(q(x-v)=0\) for every \(v\geq0\), so

\[
f_t(x)=c\nu_t([0,x]).
\]

This proves the claimed monotonicity and completes the theorem.

## 6. An explicit description of the residual law

The flip process also describes the residual without reference to the original rate-\(2\) process. Let \(S_1<S_2<\cdots\) be the points of a rate-\(1\) process, and put

\[
R=\sum_{n\geq1}e^{-S_n},\qquad
A=\sum_{n\geq1}(-1)^{n+1}e^{-S_n}.
\]

If the initial bit is zero, the target is \(A\); if it is one, the target is \(1-A\). The initial bit is independent and fair. Here \(A\sim\operatorname{Beta}(1,2)\), since \(A\stackrel d=U(1-A')\), and the density \(2(1-a)\) satisfies this recursion; uniqueness follows by contraction. Consequently, for almost every \(t\),

\[
\nu_t=(1-t)\mathcal L(R\mid A=t)
+t\mathcal L(R\mid A=1-t),
\]

with the weakly continuous extension defined above at the remaining quantiles. This description is not needed for the density-bound proof.

## Source and exact problem statement

James Allen Fill and Wei-Chun Hung, **Density functions for QuickQuant and QuickVal**, Electronic Journal of Probability **28** (2023), paper 5, 1–50. Verified preprint: <https://arxiv.org/abs/2109.14749>, version 1 dated September 29, 2021; full text <https://arxiv.org/pdf/2109.14749v1>.

- Remark 3.7 explicitly conjectures the uniform bound \(e^{-\gamma}\).
- Theorem 3.1 proves the previous bound \(10\).
- Theorem 4.4 supplies continuity of \(f_t\) for interior quantiles.
- Proposition 5.5 gives the distribution-function recursion.
- Lemma 7.8 and Corollary 7.11 supply uniform-in-\(x\) and joint density continuity, although the proof above needs only continuity for each individual density.
- Remark 8.4(b) explicitly considers global log-concavity and conjectures unimodality. These are separate questions; the present factorization does not by itself establish unimodality.

All section and theorem numbers above refer to the cited arXiv version. The publication DOI is <https://doi.org/10.1214/22-EJP899>.

## Appendix. An upward corner rules out global log-concavity

Fill and Hung, Remark 8.4(b), raise the possibility of global log-concavity and conjecture unimodality even if log-concavity fails. The following observation gives a negative answer to the former possibility for a nonempty interval of quantiles. It does not disprove unimodality.

**Proposition.** If \(1/3<t<1/2\), then the continuous density \(f_t\) has an upward jump in its first derivative at \(x_0=1-t\), where \(f_t(x_0)>0\). Consequently \(f_t\) is not log-concave. By reflection the same conclusion holds for \(1/2<t<2/3\).

**Proof.** For \(w\in[0,1]\), put

\[
A_w=2-w+J(w),\qquad
H(z)=\int_0^1\mathbb E\!\left[
\frac{z}{A_w\{A_w+(1-w)z\}}\right]dw\quad(z\ge0),
\]

and set \(H(z)=0\) for \(z<0\). Since \(A_w\ge1\), differentiation under the integral is justified on compact subsets of \([0,\infty)\), and

\[
H(0)=0,\qquad
H'(z)=\int_0^1\mathbb E[A_w+(1-w)z]^{-2}\,dw>0.
\tag{A1}
\]

We claim that for \(t<x<2t\),

\[
f_t(x)=H\!\left(\frac{x-t}{t}\right)
+H\!\left(\frac{x-(1-t)}{1-t}\right).
\tag{A2}
\]

In this range the first two pivots must be on opposite sides of the target. If both are above the target, each of the first two retained lengths exceeds \(t\), forcing \(J(t)>2t\). If both are below it, their sum exceeds \(2(1-t)>2t\).

Consider a first pivot \(r>t\), followed by a pivot \(l<t\). Their joint density on \(0<l<t<r<1\) is \(dr\,dl/r\). Set

\[
s=r-l,\qquad w=(t-l)/s.
\]

Then \(r=t+(1-w)s\), \(l=t-ws\), the absolute Jacobian is \(s\), and the remaining cost has an independent copy of \(J(w)\). Hence

\[
J(t)=r+s+sJ(w)=t+sA_w.
\]

For \(t<x<2t\), the substitution \(s=(x-t)/A_w\) satisfies \(0<s<t\). Both upper restrictions \(s<t/w\) and \(s<(1-t)/(1-w)\) are therefore inactive (with infinite bounds at the appropriate endpoints). The density contribution is

\[
\int_0^1\mathbb E\!\left[
\frac{x-t}{A_w\{tA_w+(1-w)(x-t)\}}\right]dw
=H\!\left(\frac{x-t}{t}\right).
\]

Reflecting the other order of the two pivots gives the second term in (A2). To check its restrictions directly when \(x>1-t\), the corresponding retained length is at most \(x-(1-t)<3t-1<t\), so they are again inactive. When \(x\le1-t\), that contribution is zero. These contributions have continuous densities, so the formula, initially obtained almost everywhere, holds pointwise for the continuous version \(f_t\).

Now \(t<1-t<2t\). The first term of (A2) is smooth and positive at \(x_0=1-t\). The second term starts there with right derivative \(H'(0)/(1-t)\). Thus

\[
f'_{t,+}(x_0)-f'_{t,-}(x_0)
=\frac{H'(0)}{1-t}>0.
\tag{A3}
\]

The corresponding jump of the logarithmic derivative equals (A3) divided by \(f_t(x_0)>0\). A concave function has nonincreasing one-sided derivatives, so \(\log f_t\) cannot be concave. Finally \(J(t)\stackrel d=J(1-t)\) gives the reflected range. \(\square\)

For example, the density at target \(t=2/5\) has this upward corner at \(x=3/5\) in the \(J\) normalization, or at \(x=8/5\) for the total normalized cost \(Z=1+J\). Both slopes at the corner are positive, so the corner does not obstruct unimodality.

The [initial-run decomposition](nonmedian-corner.md) extends the interior derivative jump to every nonmedian interior quantile, including the boundary cases of the interval treated here.
