# Conditioning on the root splits gives both signs at the transition

**Research note · 8 December 2026.** Proposed proof awaiting independent review. We use the [entropy rank experiment](entropy-ranks.md), with the tree receiving the head start chosen uniformly after exposing all root splits. This leaves the unconditional probabilities unchanged. At the [local transition](beta-transition.md), the gap between two specified adjacent ranks is eventually positive. Conditional on the roots, that same gap is negative with probability tending to one half.

## Statement

Use $`a=a_*`$, the reflected entropy variable $`X=-Y_a`$, its density $`f`$, distribution function $`F`$, log density $`\ell`$, and contact point $`x_c=-x_*/48`$. Write $`p=F(x_c)`$ and $`r=\ell'(x_c)`$. The facts needed are
```math
 \ell''(x_c)=\ell'''(x_c)=0,\qquad \ell^{(4)}(x_c)<0 .
```
Let $`N=n+1`$, $`h=1/n`$, $`j=np+O(1)`$ an integer, and let $`U_1,\ldots,U_N`$ be the independent root splits. Given these splits choose a uniform index $`I`$ independently, add $`h`$ to the entropy of tree $`I`$, and count how many other entropies it beats. Write $`T_n`$ for the conditional probability of count $`j+1`$ minus that of count $`j`$, averaging over the index and all remaining splits. Take depth $`n^2`$ or $`n`$.

For $`u\le1/2`$, $`v=1-u`$, let
```math
 g_u(x)=\frac1v\mathbb E f\!\left(\frac{x+\mu-H(u)-uX}{v}\right),
 \qquad H(u)=-u\log u-v\log v,\qquad \mu=\mathbb EH(U).
```
Extend by symmetry to $`u>1/2`$. This is the conditional density of the limit given the root. Define
```math
 \xi(u)=-\frac{g_u''(x_c)-2r g_u'(x_c)+r^2g_u(x_c)}{f(x_c)^2}.
```

**Theorem.** The following statements hold without assuming global log-concavity at the threshold.
```math
 \begin{aligned}
 n^4\mathbb E T_n&\longrightarrow
 -\frac{p(1-p)\ell^{(4)}(x_c)}{2f(x_c)^3}>0,\\
 n^{7/2}T_n&\ \Longrightarrow\ N(0,\operatorname{Var}\xi(U)),
 \qquad 0<\operatorname{Var}\xi(U)<\infty .
 \end{aligned}
```
Consequently $`\Pr(T_n<0)\to1/2`$. The first limit is the [local rank calculation](entropy-ranks.md#what-happens-at-the-candidate-threshold). The second shows why ordering cannot be proved separately for every configuration of roots, even after symmetrizing all tree labels.

## Reduction to the limit variables

Work first with $`N`$ independent copies of $`X`$ given their respective roots. Use $`T_n`$ temporarily for the corresponding conditional gap. The [coupling estimate](entropy-ranks.md#why-finite-trees-suffice) makes the expected absolute difference of the two conditional gaps exponentially small. Indeed couple using the same roots and index. A change of the gap statistic, which takes values in $`\{-1,0,1\}`$, costs at most twice the indicator of a changed count. Conditional expectation contracts the $`L^1`$ norm.

Write $`g_i=g_{U_i}`$ and let $`F_i`$ denote its distribution function. The [split regularity](split-shape.md#analyticity-and-strict-positivity) and the displayed conditional density formula give uniform bounds on every fixed derivative of $`g_u`$ and uniform tightness. The conditional densities are jointly continuous in $`x,u`$, including at $`u=0,1`$, and strictly positive. On each compact spatial interval they have a common positive lower bound and the $`F_i`$ stay uniformly away from zero and one.

## Linear term in the random roots

Define
```math
 \xi_n(u)=n^3N\big(\mathbb E[T_n\mid U_1=u]-\mathbb E T_n\big).
```
We show $`\xi_n\to\xi`$ uniformly. Let $`f_t=(1-t)f+t g_u`$ for $`0\le t\le1/2`$, with distribution function $`F_t`$ and quantile $`Q_t`$. Let $`\Delta_n(t)`$ be the unconditional rank gap for independent observations with density $`f_t`$. Replacing the root law by a mixture with a point mass at $`u`$ and expanding its $`N`$-fold product gives $`\xi_n(u)=n^3\Delta_n'(0)`$ by symmetry, using a right derivative.

For clarity put $`b_{n,k}(v)=\binom nk v^k(1-v)^{n-k}`$. Then
```math
 \Delta_n(t)=\int f_t(x-h)
 \left[b_{n,j+1}(F_t(x))-b_{n,j}(F_t(x))\right]dx .
```
Insert a smooth compact cutoff $`\chi(x)`$ equal to one near $`x_c`$. The error and its first $`t`$-derivative are exponentially small uniformly for all sufficiently small $`t`$. Indeed outside that neighborhood $`F_t`$ stays separated from $`p`$, and the derivative of each binomial mass is $`n`$ times a difference of two masses of size $`n-1`$. The densities have unit integral and their $`t`$-derivatives have $`L^1`$ norms at most two.

Set $`R_t(v)=\chi(Q_t(v)) f_t(Q_t(v)-h)/f_t(Q_t(v))`$. Changing variables and integrating the binomial difference by parts gives
```math
 \Delta_n(t)=\frac{\mathbb E R_t'(B)}{(n+1)(n+2)}+O(e^{-c n}),
 \qquad B\sim\operatorname{Beta}(j+2,n-j+1),
```
with the same error bound for one $`t`$-derivative, possibly decreasing $`c>0`$. On a fixed neighborhood of $`p`$,
```math
 n R_t'(v)=-\frac{(\log f_t)''(Q_t(v))}{f_t(Q_t(v))}+O(n^{-1}) .
```
This expansion holds also after one $`t`$-derivative, by Taylor's theorem, the uniform derivative bounds, and the implicit derivative of $`F_t(Q_t(v))=v`$. On the rest of the support of the cutoff the differentiated left side is $`O(n)`$, which is harmless by exponential concentration of $`B`$. The leading functions and their $`t`$-derivatives are uniformly Lipschitz near $`p`$. Consequently $`\xi_n(u)`$ converges uniformly to the $`t`$-derivative at zero of the displayed leading term evaluated at $`p`$. Since $`\ell''(x_c)=\ell'''(x_c)=0`$, differentiation of the denominator and quantile contributes zero. The result is precisely $`\xi(u)`$.

The function $`\xi`$ is continuous and centered, since each $`\xi_n`$ is centered. Its variance is positive. Otherwise $`\xi`$ vanishes identically by full support. With $`A=(\partial_x-r)^2 f`$, the coefficient of $`u^m(\log u)^m`$ in $`(\partial_x-r)^2g_u(x_c)`$ as $`u\downarrow0`$ is
```math
 \frac{A^{(m)}(x_c+\mu)}{m!}\qquad (m\ge0).
```
Indeed the argument of $`f`$ differs from $`x_c+\mu`$ by $`u\log u/(1-u)`$ plus a function analytic at zero of order $`O(u(1+|X|))`$. The prefactors from differentiation are analytic with constant coefficient one. Expanding to order $`m`$ under expectation leaves an error $`O(u^{m+1}(1+|\log u|^{m+1}))`$ by bounded derivatives and finite moments. The highest power of $`\log u`$ at order $`m`$ can only come from taking $`u\log u`$ in each of the $`m`$ factors. If the function vanished identically all coefficients would vanish, by successive comparison of powers and logarithms. Analyticity would force $`A\equiv0`$, making $`f`$ an exponential times an affine function. This contradicts positivity and integrability on the line.

## A bound for differences of conditional rank probabilities

For any subset of $`m=n+O(1)`$ indices form
```math
 B(z,x)=\prod_i[1+(z-1)F_i(x)]
```
and let $`B_{-i}`$ omit factor $`i`$. If $`b`$ is smooth with support in a fixed compact interval and uniformly bounded derivatives of each fixed order, then for each fixed integer $`q\ge0`$,
```math
 \left|\int b(x)[z^k](z-1)^q B(z,x)\,dx\right|
 \le C_q n^{-q-1}.
 \tag{1}
```
The bound is uniform in the roots and $`k`$.

For $`q=0`$ write $`B_k=[z^k]B`$. We have $`B_k\le (B_{-i})_{k-1}+(B_{-i})_k`$. Sum over $`i`$ and use the common positive density lower bound on the compact interval. Each sum with weights $`g_i`$ integrates to at most one because
```math
 \partial_x\Pr\{S_x\ge k\}=\sum_i g_i(x)(B_{-i})_{k-1},
```
where $`S_x`$ counts the selected observations at most $`x`$. This proves (1) at zero.

For $`q>0`$ write $`G=\sum_i g_i`$ and use
```math
 (z-1)^q B
 =\frac{(z-1)^{q-1}}{G}\partial_x B
 +\sum_i\frac{g_i F_i}{G}(z-1)^{q+1}B_{-i}.
```
Integrate the first term by parts. It lowers the exponent by one at cost $`O(1/n)`$ in the amplitude and its required derivatives. The second raises the exponent by one at bounded total cost, since each of the $`m`$ amplitudes and its required derivatives is $`O(1/n)`$. These bounds follow from $`G\ge c m`$ on the compact interval.

Iterate until the exponent reaches zero or $`q+1`$ steps have been taken, where $`q`$ is the initial exponent. Reaching zero requires at least $`q`$ lowering steps, so the base bound suffices. Otherwise after $`d`$ lowering steps the exponent is $`l=2q+1-2d`$. On the unit circle, $`|B(e^{it},x)|\le e^{-c n t^2}`$ for $`|t|\le\pi`$ on the compact interval, since all probabilities stay away from the endpoints. Fourier coefficient extraction therefore gives
```math
 \left|[z^k](z-1)^l B\right|\le C_l n^{-(l+1)/2}.
```
Together with $`n^{-d}`$ this proves (1).

## Remainder and limit

At zero head start all ranks are uniform after randomizing the chosen index, for each fixed root configuration. Subtracting this zero gap gives
```math
 T_n=-\frac1N\sum_i\int
 [g_i(x-h)-g_i(x)]\,[z^{j+1}](z-1)B_{-i}(z,x)\,dx ,
```
where the full product uses all $`N`$ indices. We can restrict to a fixed compact interval with a smooth cutoff at exponentially small cost for every root configuration. Indeed outside a sufficiently large interval all $`F_i(x)`$ are simultaneously below $`p-\epsilon`$ or above $`p+\epsilon`$, and a binomial tail bound by stochastic comparison applies. The density differences have bounded $`L^1`$ norms.

Replace two distinct root coordinates independently by fresh values and take the alternating difference over the four configurations. In a summand whose index is neither replaced coordinate, each replacement produces a factor $`(z-1)`$ times a difference of distribution functions. The amplitude including the density difference and cutoff is $`O(h)`$ in every fixed derivative norm. By (1) with $`q=3`$ the integral is $`O(h n^{-4})`$. In each of the two exceptional summands only one additional factor appears, giving $`O(h n^{-3})`$ by (1) with $`q=2`$, before division by $`N`$. Thus every mixed second replacement difference of $`T_n`$ is $`O(n^{-5})`$.

Decompose $`T_n`$ into its mean, the sum of its one-coordinate projections, and a remainder. The variance of the remainder is bounded by one quarter the sum over unordered pairs of the expected squared mixed replacement differences. To see this, let $`P_i`$ average over coordinate $`i`$ and expand the identity as $`\prod_i(P_i+(I-P_i))`$. This gives orthogonal components indexed by the coordinates on which $`I-P_i`$ acts. For each pair, the expected square of the mixed replacement difference equals four times the summed squared norms of components containing both coordinates, by two applications of the independent-copy variance identity. Summing counts every component of order at least two at least once.

Hence
```math
 T_n=\mathbb E T_n+\frac{1}{N n^3}\sum_{i=1}^N\xi_n(U_i)
      +O_{L^2}(n^{-4}).
```
The mean is $`O(n^{-4})`$. The centered summands converge uniformly to $`\xi`$, so replacing them by $`\xi(U_i)`$ after scaling by $`n^{7/2}`$ costs $`o(1)`$ in $`L^2`$. The ordinary central limit theorem and the coupling prove the result.

The conclusion concerns a conditional proof strategy. It is compatible with the desired unconditional ordering and gives no evidence of a failure of log-concavity at the threshold.

## An obstruction at every positive parameter

For every fixed $`a>0`$ there are an interior fraction $`p_a`$ and a constant $`C_a<\infty`$ such that for $`j=np_a+O(1)`$ and all sufficiently large $`n`$, the conditional gap satisfies $`\Pr(T_n<0)\ge e^{-C_a n}`$. This includes ordinary Quicksort. Here the probability refers to the actual beta roots. No assumption on the log-concavity of the limit is needed.

To see this, retain the genuine law in all subtrees and change only the distribution of the root split. Write $`f`$ for the density of $`X=-Y_a`$ at this parameter, $`\ell=\log f`$ and $`P_a`$ for the beta law. At a root split of zero the conditional density is $`g_0(x)=f(x+\mu)`$. From the [left-tail theorem](beta-left-curvature.md) for the reflected variable,
```math
 -\ell''(x)\asymp e^{b x},\qquad b=\log 2/(\log 2-\mu),\qquad x\to+\infty .
```
Indeed the rate function and its second derivative multiply by two under translation by $`\log 2-\mu`$, and the second derivative is continuous and strictly positive.

Choose a large $`x`$ and set $`\theta=g_0(x)/(f(x)+g_0(x))`$. The root law $`\theta P_a+(1-\theta)\delta_0`$ produces the density $`q=\theta f+(1-\theta)g_0`$. The two terms have equal weight at $`x`$, so
```math
 (\log q)''(x)
 =\tfrac12[\ell''(x)+\ell''(x+\mu)]
   +\tfrac14[\ell'(x+\mu)-\ell'(x)]^2>0
```
for sufficiently large $`x`$. Indeed the first term is $`O(e^{bx})`$ in magnitude, whereas the difference of scores has magnitude comparable to $`e^{bx}`$ by integration over an interval of fixed positive length. Fix such an $`x`$. By continuity in the root, replacing $`\delta_0`$ by $`P_a`$ conditioned on $`(0,\epsilon)`$ preserves the strict sign for small fixed $`\epsilon>0`$. Call the resulting root law $`P'`$ and the resulting output density $`\widetilde f`$, with distribution function $`\widetilde F`$.

Take $`p_a=\widetilde F(x)`$. Under independent roots of law $`P'`$, the [interior rank formula](entropy-ranks.md#what-happens-at-the-candidate-threshold) gives $`n^3\mathbb E_{P'} T_n\to-(\log \widetilde f)''(x)/\widetilde f(x)<0`$. The finite-depth coupling continues to apply, since only the first generation has changed. The mean square truncation error is bounded by $`\operatorname{Var}(X)q_a^{d-1}`$ with $`q_a=(a+1)/(2a+1)`$ and the new limit density is bounded. Because $`|T_n|\le1`$, the event $`T_n<0`$ has probability at least $`c n^{-3}`$ under $`(P')^N`$. The likelihood ratio $`dP'/dP_a`$ is bounded by a finite constant $`K`$. The genuine probability is therefore at least $`c n^{-3}K^{-N}`$, as asserted.
