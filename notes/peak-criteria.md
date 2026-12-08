# Counting peaks and testing log-concavity from split parameters

**Research note · 8 December 2026.** These proposed equivalences are exact infinite tests. A failed finite test is conclusive. Passing a finite set of tests alone gives no upper bound on the number of peaks and no proof of log-concavity.

The input is the law of a split vector $`V=(V_1,\ldots,V_b)`$ of fixed finite length with nonnegative entries summing to one and nonconstant entropy $`H=-\sum_i V_i\log V_i`$. Let $`\mu=\mathbb E H`$ and $`C=1-H/\mu`$. In [Broutin and Holmgren's normalization](https://arxiv.org/pdf/1102.2541#page=6) the centered limit solves
```math
 X\stackrel d=C+\sum_i V_i X_i
```
with fresh independent copies. We use the [density argument](split-shape.md) to ensure strict positivity, real analyticity and exponential decay of the density $`f`$ and its derivatives. A peak means a strict local maximum, including a flat-topped critical point of finite even order. An analytic nonconstant density cannot have a plateau.

## Compute the moments once

Write $`m_j=\mathbb E X^j`$ for **raw** moments, with $`m_{-1}=0`$, $`m_0=1`$ and $`m_1=0`$. For $`n\ge2`$ use
```math
 m_n=\frac{\displaystyle
 \sum_{\substack{r+j_1+\cdots+j_b=n\\0\le j_i<n}}
 \binom{n}{r,j_1,\ldots,j_b}
 \mathbb E\!\left[C^r\prod_i V_i^{j_i}\right]\prod_i m_{j_i}}
 {1-\mathbb E\sum_i V_i^n}.
```
This follows by expansion. The denominator is positive because a genuine split occurs with positive probability. For Dirichlet parameters $`\alpha_i>0`$ and $`S=\sum_i\alpha_i`$, the mixed moments in this expression follow by differentiating
```math
 \mathbb E\prod_i V_i^{s_i}=
 \frac{\Gamma(S)}{\Gamma(S+\sum_i s_i)}
 \prod_i\frac{\Gamma(\alpha_i+s_i)}{\Gamma(\alpha_i)} .
```
Each factor $`V_i\log V_i`$ increments the corresponding exponent by one and takes one derivative. The criteria below therefore depend only on the parameters. They do not require density inversion.

## How many peaks?

**Theorem 1.** The density has at most $`k`$ peaks if and only if the following test succeeds for every $`n\ge1`$. Find a real polynomial $`P(x)=\sum_{\ell=0}^{2k-1}p_\ell x^\ell`$ satisfying
```math
 \mathbb E P'(X)=1,\qquad
 A_n(P)=\left[
 \sum_{\ell=0}^{2k-1} p_\ell (i+j+\ell)m_{i+j+\ell-1}
 \right]_{0\le i,j\le n}\succeq0 .
```
The symbol $`\succeq0`$ means positive semidefinite. Each finite test has linear constraints and a matrix linear in the unknown coefficients. The polynomial may be chosen afresh at each size. The exact peak count is the least successful $`k`$ across all sizes, or infinity if none succeeds. In particular, to have exactly $`k>1`$ peaks one must pass all tests for $`k`$ and fail some test for $`k-1`$.

**Proof.** For a polynomial $`q`$ of degree at most $`n`$ the quadratic form is
```math
 \mathbb E[(Pq^2)'(X)]=\int_{\mathbb R} q(x)^2[-P(x)f'(x)]\,dx .
```
If there are $`j\le k`$ peaks, there are exactly $`2j-1`$ sign changes of $`f'`$. Indeed the extrema alternate and the density tends to zero at both ends. With finitely many extrema its derivative must begin positive and end negative, apart from isolated zeros. Take the monic polynomial with these sign-changing zeros, ignoring stationary points with no sign change. Then $`-Pf'\ge0`$ and its integral is positive. Normalize to obtain the test.

Conversely choose feasible polynomials at increasing sizes, divide their coefficient vectors by their Euclidean norms, and pass to a subsequence on the unit sphere. The nonzero limit polynomial passes all the positive semidefinite inequalities by closedness. The normalization need not be retained in this step. The polynomial test lemma below gives $`-Pf'\ge0`$ everywhere, so every sign change of $`f'`$ requires a distinct real root of $`P`$. Between any two strict maxima there is a minimum, and every strict extremum of this analytic density changes the derivative sign. Thus $`2k-1`$ available roots allow at most $`k`$ maxima.

If the number is exactly $`k`$, the polynomial of minimal degree is unique up to positive scaling. Its ordered roots alternate between peaks and valleys, starting with a peak. Thus the criterion also identifies the locations in the limit. The compactness proof shows convergence of normalized feasible vectors at this minimal degree.

### The one-peak test

Here $`P(x)=x-u`$. The possible mode values form nested intervals given by
```math
 \left[(i+j+1)m_{i+j}-u(i+j)m_{i+j-1}\right]_{i,j=0}^n\succeq0 .
```
At size $`n=1`$ the condition is $`|u|\le\sqrt{3m_2}`$. The intervals shrink to the mode if the law is unimodal, and become empty at a finite stage otherwise. This is related to the classical moment test via Khintchine's characterization. See [Bryc, Dembo and Jiang, Proposition A.2](https://users.stat.umn.edu/~jiang040/papers/Ann_Bryc_Dembo_Jiang.pdf#page=34) for a symmetric example and [Wang, Ding and Chang, equations (5)–(8)](https://scoap3-prod-backend.s3.cern.ch/media/files/84006/10.1016/j.physletb.2024.138568.pdf#page=2) for an unknown mode on a compact interval.

## When is the density log-concave?

The [Gaussian test](gaussian-criterion.md) gives an equivalent formulation with only two continuous variables. The [rank test](entropy-ranks.md) uses only leaf entropies of finite trees. A [smaller matrix pair](curvature-moments.md) recovers the infimum of the negative log curvature. The infinite tests below use moments of the original law alone.

**Theorem 2.** Index the rows and columns of $`B_n`$ by pairs $`(i,j)`$ of nonnegative integers with $`i+j\le n`$. For row $`(i,j)`$ and column $`(k,l)`$ put $`a=i+k,\ d=j+l`$ and set
```math
 (B_n)_{(i,j),(k,l)}
 =(a+d+2)m_a m_d
 -a m_{a-1}m_{d+1}-d m_{a+1}m_{d-1}.
```
Then
```math
 \boxed{\quad f\text{ is log-concave}\quad\Longleftrightarrow\quad
 B_n\succeq0\text{ for every }n\ge0.\quad}
```
No mode or auxiliary variable has to be fitted. Equivalently, every finite matrix is positive definite. For these analytic densities log-concavity implies strict log-concavity in the chord sense, since any affine segment of $`\log f`$ would extend to the whole line. The test does not assert strictly negative second derivative at each point.

**Proof.** A positive differentiable density is log-concave precisely when its score $`f'/f`$ is nonincreasing. This is equivalent to nonnegativity everywhere of
```math
 W(x,y)=-(x-y)[f'(x)f(y)-f(x)f'(y)].
```
For a real polynomial $`Q`$ of total degree at most $`n`$, integration by parts gives
```math
 \iint Q^2 W
 =\mathbb E\big[(\partial_x-\partial_y)((x-y)Q^2)(X_1,X_2)\big].
```
The right side has matrix $`B_n`$ by expanding in monomials. The lemma below proves the converse. If $`W\ge0`$ it is positive on an open set, since a constant score is impossible. Thus every nonzero polynomial gives a strictly positive integral. Using all monomials of degree at most $`n`$ in **each** variable gives an equivalent hierarchy. A witness in any polynomial basis suffices.

### Polynomial test lemma

Suppose a continuous real function $`w`$ in one or two variables satisfies $`\int e^{c\|x\|}|w(x)|\,dx<\infty`$ for some $`c>0`$. Then $`\int q^2 w\ge0`$ for every real polynomial if and only if $`w\ge0`$ everywhere. Indeed, polynomials are dense in $`L^2(|w|\,dx)`$. A function orthogonal to all polynomials would give a finite signed measure with density equal to that function times $`|w|`$, an exponential moment by Cauchy–Schwarz, and all moments zero. Its Fourier transform is analytic near the real space and vanishes by its Taylor series and analytic continuation. Fourier uniqueness proves density. Now approximate the indicator of a bounded ball on which $`w<0`$ in that space. The squares converge in $`L^1(|w|\,dx)`$, a contradiction. The exponential assumptions above follow from the bounds on $`f,f'`$.

## Parameter regions and limits of the tests

Under weak convergence of split laws at fixed arity with a nonconstant-entropy limit, all the moments vary continuously by the recurrence and continuity of entropy on the closed simplex. Thus the log-concave region and each region with at most $`k`$ peaks are closed relative to this parameter space. For the peak criterion one may use the intersection over all sizes of the tests with a unit coefficient vector, by the proof of Theorem 1. This change of normalization need not be equivalent at a single finite size. Projection with that compact sphere preserves closedness. In particular a strict obstruction persists on a neighborhood. These facts alone do not imply a single transition point along a one-parameter family.

* The [single-variable test](beta-matrix.md) proves that it suffices to test products $`Q(x,y)=P(x)P(y)`$ in Theorem 2. The [continuum calculation](beta-continuum.md) and [large-parameter bound](beta-range.md) rule out all real symmetric beta parameters from 12.75 on. [Fourier inversion](beta-transition.md) lowers this bound to a local threshold near 12.009495398726.
* [A geometric number of unary steps before each balanced split](geometric-peaks.md) gives a parameter criterion for infinitely many peaks as well as a unimodal regime. Log-concavity fails throughout this family.
