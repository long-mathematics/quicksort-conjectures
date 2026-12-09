# Which Quicksort shape results survive a change of split?

**Research note · 8 December 2026.** The arguments below and in the companion notes are drafts awaiting independent review. The literature references identify starting points. We make no priority claim.

| Question about the centered split-tree limit | Conclusion |
|---|---|
| Does it have a positive, analytic density? | Yes for every nondegenerate limit in the model below, even with discrete splits. The density and all derivatives decay exponentially. |
| Is it unimodal? | Binary examples have arbitrarily many strict local maxima, even with a positive smooth split density. [Allowing unary splits](geometric-peaks.md) gives infinitely many in one fixed law. |
| Is it log-concave for symmetric Dirichlet splits? | In the binary case the [largest globally log-concave parameter](critical-saddle.md) is near 12.009495398726. Whether every smaller parameter is log-concave remains open. The [median-of-three proof](../research/limiting-densities/median-of-three/beta2-global-proof.pdf) gives strict negative curvature everywhere at parameter 2. |
| Is there a neighborhood of the uniform binary split parameter with global log-concavity? | Yes in open neighborhoods of both the uniform and median-of-three parameters, including [asymmetric perturbations](asymmetric-beta.md). Their sizes remain unknown. |
| Is the far left tail log-concave? | [Yes for all Dirichlet splits with positive parameters](beta-left-curvature.md), uniformly on compact parameter sets. |
| Is skewness always positive? | A two-point mixture of binary split shapes gives negative third moment. |
| Is the left tail doubly exponential? | [Yes, with a rate determined by the mean and maximum possible split entropy](split-tails.md). All Dirichlet splits with positive parameters admit a common periodic correction for the left tail and density. Constancy is a separate question for each law. |
| Must high derivatives have extra sign changes? | Yes, with unbounded excess when a split never puts the whole mass on one child, by the tail bound and Paper 2. |

## Model and prior work

Let $`V=(V_1,\ldots,V_b)`$ be a random probability vector of fixed finite length $`b\ge2`$. At distinct vertices use independent copies. Write
```math
 H=-\sum_i V_i\log V_i,\qquad \mu=\mathbb E H,\qquad
 C=1-H/\mu,\qquad p_0=\Pr(\max_i V_i=1).
```
Here $`0\log0=0`$. Assume $`H`$ is nonconstant, so $`p_0<1`$ and $`\mu>0`$. In the normalization of [Broutin and Holmgren, Theorem 2.1](https://arxiv.org/pdf/1102.2541#page=6), the centered total path length divided by the number of items converges in law to the unique centered, finite-variance solution
```math
 X\ \stackrel d=\ C+\sum_i V_i X_i
```
with independent copies $`X_i`$ independent of the split. A random permutation of the components does not change the equation. For $`V=(U,1-U)`$ with $`U`$ uniform this is the ordinary Quicksort law. Constant entropy would give the zero solution at this normalization.

* [Leckey, Theorem 4.11](https://arxiv.org/pdf/1604.05787#page=16) proves existence of a Schwartz density assuming a power upper bound on the probability that the largest weight is within $`x`$ of one. [Zacharovas](https://arxiv.org/abs/1605.04018) proves exponential Fourier decay for ordinary Quicksort.
* [Alsmeyer and Dyszewski, Theorems 3.4 and 4.1](https://arxiv.org/pdf/1510.06451#page=8) give the exponential-moment domain and a right-tail theorem for the more general nonhomogeneous smoothing transform. Delete zero weights and order the rest. The second weight is at most one half, the sum of weights is one, the toll is bounded and $`q=\mathbb E\sum_i V_i^2<1`$. These facts give the required contraction and weight bounds. The [tail note](split-tails.md) spells out the extra hypothesis for their right-tail equivalent.
* The proofs below use the distributional equation alone. In particular, one should take care with the final exponential-moment clause in Broutin and Holmgren when $`p_0>0`$. Finiteness for **every** real parameter is impossible in that case. This observation concerns the domain of finiteness and does not dispute the weak convergence statement.

## Exponential moments

In an independent split tree let $`L_v`$ denote the mass of vertex $`v`$, starting at one and multiplying by each edge weight. Put $`X^{[n]}=\sum_{|v|<n}L_v C_v`$. The level sums are orthogonal martingale differences with variance $`q^j\operatorname{Var}(C)`$ at level $`j`$. Their sum converges in mean square to the fixed point, with variance $`\operatorname{Var}(C)/(1-q)>0`$.

For $`M(r)=\mathbb E e^{rX}`$ one has
```math
 M(r)<\infty\quad\Longleftrightarrow\quad p_0 e^r<1.
```
Indeed, a split at a vertex of the probability simplex contributes $`p_0 e^r M(r)`$ to the recursion, and the remaining contribution is positive. Conversely on any compact interval $`J`$ in this domain containing zero choose $`D>0`$ such that
```math
 \mathbb E\exp\{rC-Dr^2(1-\textstyle\sum_iV_i^2)\}\le1\qquad(r\in J).
```
Near zero take $`D>\mathbb E C^2/[2(1-q)]`$ and use Taylor's theorem. Elsewhere increase $`D`$ using compactness and monotone decrease to $`p_0 e^r<1`$. Induction on the depth bounds the truncated transform by $`e^{Dr^2}`$ throughout $`J`$. Fatou's lemma proves the claim.

## Analyticity and strict positivity

For $`r\in J`$ write $`\phi_r(t)=M(r+it)/M(r)`$. This is the characteristic function under the exponential tilt of parameter $`r`$. Under that tilt the split law is reweighted by
```math
 e^{rC}\prod_i M(rV_i)/M(r).
```
This multiplier has expectation one and is bounded below uniformly on $`J`$ by boundedness of the toll, Jensen's inequality and compactness. Conditional on the split the child tilts are $`rV_i\in J`$. Let $`\mathbb E_r`$ denote expectation over the reweighted split. Then
```math
 |\phi_r(t)|\le \mathbb E_r\prod_i|\phi_{rV_i}(tV_i)|.
```

Take $`0<\delta<1/b`$ such that two weights exceed $`\delta`$ with positive probability, uniformly at least $`p>0`$ under these tilts. The tilted variances have a positive minimum on $`J`$ and third absolute moments are uniformly bounded. Choose $`h>0`$ small so $`|\phi_r(t)|<1`$ on $`0<t\le h/\delta`$ uniformly in the sense of a strict gap on each compact subinterval away from zero. By compactness there exist $`0<A<1`$ and then $`c>0`$ so small that
```math
 e^{ct}|\phi_r(t)|<A\quad(h\le t\le h/\delta),\qquad
 e^{bch}(1-p+pA)<1.
```
Suppose there is a first later contact with $`A`$, taking the maximum over $`r\in J`$. Since $`\sum_i V_i=1`$, the exponential factor splits exactly. At least one child argument is at least $`h`$, hence its weighted modulus is at most $`A`$. This includes a child of weight one at the contact itself. With probability at least $`p`$ there is a second such child. Every smaller argument costs at most $`e^{ch}`$. The product bound gives at most $`A e^{bch}(1-p+pA)<A`$, a contradiction.

Thus all the tilted characteristic functions decay exponentially. Fourier inversion extends the density $`f`$ holomorphically to a strip and gives bounded derivatives of every order for the tilted densities. Undoing the tilt gives $`|f^{(j)}(x)|\le C_{J,j}e^{-rx}`$ for $`r\in J`$. Taking both signs proves Schwartz decay. In particular, if $`p_0=0`$ every derivative decays faster than every fixed exponential.

The nonzero analytic density is positive except possibly at isolated zeros. For a split with two positive weights the convolution of their scaled densities is strictly positive at every point, since its integrand is positive almost everywhere. Further convolutions and a translation preserve this. The conditional densities are continuous and bounded by $`b\|f\|_\infty`$ by using a largest weight. Their average is therefore continuous, agrees with $`f`$ everywhere and is strictly positive.

## As many modes as desired, with two binary split shapes

Use the balanced split with probability $`1-p`$ and a randomly ordered $`(0.4,0.6)`$ with probability $`p`$. Write $`B`$ for the indicator of the second choice. Multiplying $`X`$ by $`\mu/(\log 2-H(0.4,0.6))`$ gives
```math
 Y\ \stackrel d=\ B-p+\sum_i V_iY_i,\qquad
 \operatorname{Var}Y=\frac{p(1-p)}{1-q}\le p/0.48,\qquad q\le0.52 .
```
Fix any integer $`k\ge1`$. We will force $`k+1`$ peaks, one near each of $`1,1/2,\ldots,2^{-k}`$. Take bins of half-width $`h=2^{-k}/10`$ at these centers and at successive midpoints. Fix $`n>k`$ so large that $`0.52^n/(0.48h^2)<0.025`$. The remainder after the first $`n`$ levels has variance at most $`0.52^n p/0.48`$, so a remainder of absolute value at least $`h/2`$ costs less than $`0.1p`$ in probability.

If exactly one of the first $`2^n-1`$ nodes is exceptional, at depth $`j`$, the truncated sum is $`2^{-j}-np`$ because all its ancestors are balanced and each level has total mass one. With no exception the sum is $`-np`$. For each $`j\le k`$ the single-exception event has probability $`2^j p(1-p)^{2^n-2}`$. Two or more exceptions have probability $`O_n(p^2)`$.

For small $`p`$ we have $`np<h/2`$. Each peak bin then has probability above $`0.8p`$. The midpoint centers are at least $`5h`$ from every possible unshifted single-exception value and from zero. Thus each midpoint bin has probability below $`0.2p`$. Equal bin lengths give alternating high and low density values. As the density tends to zero at both infinities, there is a local maximum between each pair of separating low points, including the two outer regions. Analyticity makes these maxima strict.

For example, already $`p=10^{-8}`$ gives at least two maxima. Use the bins $`[-0.1,0.1]`$, $`[0.65,0.85]`$ and $`[0.9,1.1]`$. The outer bins have masses above $`0.99`$ and $`0.99p`$ respectively by conditioning on the root and applying Chebyshev to the centered sum of children, of conditional variance at most $`0.52p/0.48`$. In the first nine levels, at most one exceptional node leaves the middle bin at distance at least $`0.14`$ from the truncated sum. Its probability is bounded above by
```math
 \binom{511}{2}p^2+\frac{0.52^9p}{0.48(0.14)^2}<0.30p.
```

These strict bin comparisons persist for smooth, everywhere positive binary split densities. Approximate the three possible first coordinates by symmetric smooth bumps and add a vanishing uniform component. For fixed $`p`$, the mean entropy and every finite tree sum converge under this approximation, with the original fixed rescaling. The mean-square truncation bound is uniform because the new $`q`$ stays bounded away from one. Weak convergence follows and the original limit has no atoms at the bin endpoints. This construction says nothing against unimodality in the single symmetric beta family.

## Skewness can reverse

Instead let $`B`$ mark a rare **balanced** split, with the other shape used ordinarily. With the same positive scaling the toll becomes $`T=p-B`$. Expanding the cube and conditioning on the split gives
```math
 (1-\mathbb E\textstyle\sum_i V_i^3)\mathbb E Y^3
 =p(1-p)\big[-(1-2p)+0.06\operatorname{Var}Y\big].
```
Indeed $`\mathbb E[T\sum_i V_i^2]=0.02p(1-p)`$. Since $`\operatorname{Var}Y\le p/0.48`$, the third moment is negative, for instance at $`p=1/4`$. Thus the direction of skewness in the [ordinary Quicksort reflection result](asymmetry.md) is not universal.

## Derivative sign changes

Suppose $`p_0=0`$ and let $`s_n`$ count the sign changes of $`f^{(n)}`$, allowing infinity. The preceding proof supplies all hypotheses of [Paper 2, Section 3](https://hexagonmath.org/pdf/2612.00777v1). Bounded excess would force $`f`$ to be a polynomial times a Gaussian density. This contradicts even the upper bound on the left-tail probability in the [entropy argument](split-tails.md). Since $`s_n-n`$ is nondecreasing by the mean value theorem and decay at both ends,
```math
 s_n-n\longrightarrow+\infty.
```
This applies to every Dirichlet split with positive parameters. It gives no common order of the first excess. The examples with multiple peaks already have excess at order one.
