# Split entropy and the two tails of path length

**Research note · 8 December 2026.** These are proposed arguments awaiting independent review. We use the [model, notation and density proof](split-shape.md) for the nondegenerate limit in [Broutin and Holmgren, Theorem 2.1](https://arxiv.org/pdf/1102.2541#page=6). All logarithms are natural.

Let $`h_-,h_+`$ be the essential infimum and supremum of the split entropy $`H=-\sum_i V_i\log V_i`$, with $`0\le h_-<\mu=\mathbb E H<h_+\le\log b`$. Define
```math
 A_L=\frac1\mu-\frac1{h_+},\qquad
 A_R=\frac1{h_-}-\frac1\mu,
```
taking $`A_R=\infty`$ when $`h_-=0`$. For the left side set $`Y=-X,\ A=A_L`$. For the right side set $`Y=X,\ A=A_R`$. Write $`F_*(x)=\Pr(Y>x)`$ and let $`g`$ be the density of $`Y`$.

**Tail theorem.** For $`B(x)=F_*(x)`$, $`g(x)`$ or $`\sup_{y\ge x}|F_*^{(j)}(y)|`$ at any fixed integer $`j\ge1`$, one has
```math
 \lim_{x\to\infty}\frac{\log[-\log B(x)]}{x}=\frac1A.
```
For finite $`A`$ the lower bound is $`\log[-\log B(x)]\ge x/A-O(1)`$. There is equality up to $`O(1)`$ if the relevant endpoint $`h=h_+`$ on the left or $`h=h_-`$ on the right satisfies
```math
 \Pr(|H-h|\le\epsilon)\ge c\epsilon^\kappa
 \quad\text{for all sufficiently small }\epsilon>0
```
for some $`c>0,\ \kappa\ge0`$. This includes an atom at the endpoint.

**Dirichlet splits.** With arbitrary positive parameters $`\alpha_1,\ldots,\alpha_b`$, put $`S=\sum_i\alpha_i`$. The beta marginals give
```math
 \mu=\psi(S+1)-\sum_i\frac{\alpha_i}{S}\psi(\alpha_i+1),
 \qquad \psi=\Gamma'/\Gamma .
```
Here $`h_+=\log b`$ and $`h_-=0`$. On the left the stronger [periodic conclusion below](#periodic-correction-at-a-balanced-split) applies. On the right the known, sharper result is
```math
 \log\Pr(X>x)\sim-(S-\max_i\alpha_i)x\log x.
```
Indeed, [Alsmeyer and Dyszewski, Theorem 4.1](https://arxiv.org/pdf/1510.06451#page=9) applies with maximum toll one. For small $`\delta`$ the vertex neighborhoods $`V_i>1-\delta`$ are disjoint, and the beta marginal probabilities have orders $`\delta^{S-\alpha_i}`$. Their union implies $`C>c`$ for every fixed $`c<1`$ once $`\delta`$ is sufficiently small. This verifies both their endpoint conditions (21) and (22). In particular the coefficient is $`(b-1)\alpha`$ for symmetric splits. The ordinary Quicksort values are $`A_L=2-1/\log 2`$ and right-tail coefficient one.

## Upper bounds on probabilities and densities

Let $`T`$ denote the signed toll for $`Y`$, so that $`T=H/\mu-1`$ on the left and $`T=1-H/\mu`$ on the right. In the finite-$`A`$ case $`T\le AH`$ and all positive exponential moments of $`Y`$ exist by the [moment-domain argument](split-shape.md#exponential-moments).

Write $`K(s)=\log\mathbb E e^{sY}`$. We claim $`K(s)\le As\log s+Cs-1`$ for $`s\ge1`$ with some constant $`C`$. For $`0\le r<1`$ arrange
```math
 K(r)-Ar\log r-Cr\le 1/(2b)
```
by continuity at zero and then a large $`C`$. At any first contact above a sufficiently large fixed threshold, write $`N=\#\{i:sV_i\ge1\}`$. In the transform recursion, the exponent minus the proposed bound is at most
```math
 s(T-AH)+1-N+1/2.
```
This also holds for a child of weight one at contact. For $`N\ge2`$ it is strictly negative. For large $`s`$ there is always at least one such child, and $`N=1`$ forces $`H\to0`$ uniformly since the other weights are below $`1/s`$. On the left $`T-AH=H/h_+-1`$ is then at most $`-1/2`$. On the right $`h_->0`$ excludes this case. Thus no first contact is possible after increasing $`C`$ to cover the initial compact interval strictly.

Chernoff's inequality at $`s=\exp((x-C)/A-1)`$ gives $`F_*(x)\le\exp(-c_1 e^{x/A})`$ for large $`x`$. The bounded derivative of $`g`$ implies $`g(x)^2\le 2\|g'\|_\infty F_*(x)`$ by integrating the decreasing linear lower bound to its zero. This gives the same type of upper bound for the density.

## Forcing rare splits at controlled cost

The mass of a vertex is the product of weights along its ancestral path. At any finite stage write $`w_i`$ for the current positive leaf masses, summing to one. Expanding a leaf of mass $`w`$ adds $`wH`$ to the leaf entropy $`E=-\sum_i w_i\log w_i`$ and $`wT`$ to the accumulated toll $`D`$. When exploration stops the remaining variable is $`\sum_i w_i Y_i`$ with fresh independent copies.

We use two elementary bounds.

1. If every forced split has largest weight at most $`\rho<1`$, the number of expanded vertices of mass at least $`e^{-L}`$ is $`O(e^L)`$. In fact the vertices in each shell $`[e^{-L}\rho^{-j},e^{-L}\rho^{-j-1})`$ for $`j\ge0`$ are incomparable by ancestry. Their masses sum to at most one, so there are at most $`e^L\rho^j`$ of them. Even the sum of $`1+\log(we^L)`$ over these vertices is $`O(e^L)`$.
2. For any fixed compact range of target values $`d`$, the density of the remaining sum at $`d`$ is at least $`c_2^m/2`$ for some $`0<c_2<1`$ and $`m`$ leaves. Strict positivity and continuity imply each copy's density dominates $`c_2`$ times the uniform density on $`[d-1,d+1]`$. The weighted sum of those uniforms is symmetric about $`d`$, unimodal and supported on $`[d-1,d+1]`$, so its central density is at least $`1/2`$. Unimodality follows by convolving one centered uniform at a time, since the moving average of a symmetric decreasing function decreases away from zero.

All explorations below can be stopped on the first failed condition. For fixed $`L`$ the successful trees have a deterministic size bound. To estimate success probability, sample each requested split from its conditional law given success at that node. Under this experiment the original event probability is the expectation of the product of the local success probabilities, by successive conditioning. Likewise on successful trees the conditional remaining density is continuous and bounded by $`m\|g\|_\infty`$ using a largest leaf. Its contribution gives a pointwise lower bound for $`g`$ by continuity, including at the target.

**Arbitrary endpoint law.** Fix $`0<A'<A`$. Except for the vertex-atom case on the right, one can force an event of fixed positive probability on which $`T\ge A'H`$ and $`H\ge\eta>0`$. This follows by taking entropy close enough to the appropriate endpoint, and if that endpoint is zero, restricting further to a positive-entropy subinterval. Compactness gives a common $`\rho<1`$ there.

Expand a largest leaf until $`D\ge x`$. Before each expansion $`A'E\le D<x`$, so a largest leaf has mass at least $`e^{-x/A'}`$ because $`E\ge-\log\max_i w_i`$. The shell bound forces termination in $`O(e^{x/A'})`$ steps. The overshoot is bounded by $`\|T\|_\infty`$. Apply the second bound at $`d=x-D`$ and include the cost of the splits to obtain
```math
 g(x)\ge \exp(-C_1 e^{x/A'}).
```
Integrate over $`[x,x+1]`$ for the probability bound, and let $`A'\uparrow A`$. If $`A=\infty`$ and $`p_0>0`$ the recursion gives $`g(x)\ge p_0g(x-1)`$ directly, hence the required zero rate. In that case the exact exponential rate of the right tail and density is $`\log p_0`$ on dividing their logarithms by $`x`$, using also the tilted bounds for $`r<-\log p_0`$.

**Polynomial mass near a positive endpoint.** Take $`L=x/A`$ and expand all leaves of mass $`w>e^{-L}`$. At each such split require
```math
 |H-h|\le\eta/(we^L).
```
Take $`\eta>0`$ sufficiently small so all requested splits have largest weight at most a common $`\rho<1`$. The log cost at that node is at most a constant times $`1+\log(we^L)`$. Hence success has probability at least $`\exp(-C_2e^L)`$. There are $`O(e^L)`$ leaves and their entropy is between $`L`$ and the log of their count, hence $`L+O(1)`$. Since $`|T-AH|=|H-h|/h`$, each internal vertex contributes at most $`\eta e^{-L}/h`$ to $`|D-AE|`$. Therefore $`D=x+O(1)`$. The same density bound now works at $`A'=A`$, proving the bounded remainder.

**Derivative suprema.** The half-line interpolation inequality in [Fill and Hung, Lemma 2.1](https://arxiv.org/pdf/1808.00643#page=4) bounds the order-$`j`$ supremum by a constant times $`F_*(x)^{1-j/n}`$ for any fixed $`n>j`$, using bounded higher derivatives. Conversely the order-$`j`$ forward difference of $`F_*`$ with step $`u`$ has absolute value at most $`u^j`$ times the supremum. When the remainder is bounded take $`u`$ a sufficiently large constant to make $`F_*(x+u)=o(F_*(x))`$. For a finite rate without bounded remainder take $`u=x`$. At zero rate take $`u=e^{\epsilon x}`$ for any fixed $`\epsilon>0`$ and use the exponential upper tail and zero double-log rate. In each case the absolute difference is asymptotic to $`F_*(x)`$ and the factor $`u^j`$ does not affect the asserted bounds.

## Periodic correction at a balanced split

Suppose the split law dominates a positive constant times simplex volume on some neighborhood of $`\mathbf u=(1/b,\ldots,1/b)`$. This covers every Dirichlet law with positive parameters. Take the left side, put $`A=A_L`$ and let $`a=(\log b)/\mu-1=A\log b`$. We claim that for one continuous $`a`$-periodic function $`P`$ and all three choices of $`B`$ above,
```math
 \log[-\log B(x)]=x/A+P(x)+o(1).
```
This includes the possibility of a constant function. The argument extends the [binary proof](left-refinement.md) in [Paper 1](https://hexagonmath.org/pdf/2612.00776v1). The nonconstancy argument for ordinary Quicksort in [Paper 4](../output/pdf/quicksort-shape.pdf) is specific to that law.

**Scaled transform.** The entropy deficit at the balanced split is quadratic in displacement. Thus a ball of radius proportional to $`s^{-1/2}`$ has probability at least a constant times $`s^{-(b-1)/2}`$ and on it $`T\ge a-O(1/s)`$. The bounded-error theorem applies. It gives $`K(s)=As\log s+O(s)`$ by the upper bound above and the lower bound $`e^{K(s)}\ge e^{sx} F_*(x)`$ at $`x=A\log s`$. By convexity $`\sum_i K(sV_i)\ge b K(s/b)`$, so
```math
 K(s)\ge bK(s/b)+as-\tfrac{b-1}2\log s-O(1).
```
Consequently $`K(b^n t)/(b^n t)-A\log(b^n t)`$ is bounded with summable negative increments for each $`t>0`$. With $`N=b^n`$ we get convergence
```math
 \Lambda_n(t)=K(Nt)/N-nat\ \longrightarrow\ \Lambda(t),
 \qquad \Lambda(bt)=b\Lambda(t)+bat .
```
The limit is convex and $`\Lambda(t)=At\log t+O(t)`$ on $`(0,\infty)`$. Convergence is uniform on compact subintervals by convexity.

**Differentiability.** Restricting the split recurrence to a small fixed neighborhood of a vector $`v`$ near $`\mathbf u`$, then taking the limit and shrinking the neighborhood, gives
```math
 \Lambda(t)\ge\sum_i\Lambda(tv_i)+t(H(v)/\mu-1).
```
Equality holds for the balanced vector. Thus for $`Q(t)=\Lambda(t)-t\log(t)/\mu`$ the sum $`\sum_i Q(tv_i)`$ is locally maximal there. At $`t=bs`$ perturb two arguments to $`s\pm h`$, keeping the others fixed. Then $`Q(s+h)+Q(s-h)\le2Q(s)`$ for small $`h`$. Hence the right derivative of $`\Lambda`$ is at most its left derivative, so convexity gives equality. The derivative is continuous and ranges over the real line since $`\Lambda'(bt)=\Lambda'(t)+a`$.

**Tail probability.** Put $`I(y)=\sup_{t>0}(ty-\Lambda(t))`$. The bounds at zero and infinity and the derivative range give finite, strictly positive values with interior maximizers. Thus $`I`$ is continuous and strictly increasing, and $`I(y+a)=bI(y)`$. We have
```math
 -N^{-1}\log F_*(na+y)\longrightarrow I(y).
```
Indeed the exponential Markov inequality gives the lower limit bound. Tilt $`Y-na`$ by parameter $`Nt`$ where $`\Lambda'(t)=y+\epsilon`$. The probability under this tilt of falling outside $`(y,y+2\epsilon)`$ tends to zero by applying Markov at $`t\pm h`$ in the scaled transform, with sufficiently small fixed $`0<h<t`$. Undoing the tilt gives the upper limit bound $`I(y+\epsilon)+t\epsilon`$. The maximizing parameters stay bounded by the derivative scaling, so let $`\epsilon\downarrow0`$. Monotonicity and continuity give convergence uniform on compact $`y`$-intervals.

**Density and derivative suprema.** The preceding interpolation proof, letting $`n`$ in the interpolation order tend to infinity separately and taking unit steps in the forward differences, gives the same scaled limit for every derivative supremum. Here $`I(y+1)>I(y)`$ makes all later terms negligible. This also bounds the density from above.

For the matching density lower bound require all $`b`$ child variables to belong to $`[x-a+\epsilon,x-a+2\epsilon]`$. Conditional on their values $`y_i`$, the map $`v\mapsto\sum_i v_i y_i+H(v)/\mu-1`$ exceeds $`x+\epsilon/2`$ in a small ball about the balanced vector and is below $`x-\epsilon/2`$ on a small sphere of fixed radius about it, for sufficiently small fixed $`\epsilon>0`$. Both regions are inside the neighborhood in the hypothesis, and the inner ball may depend on $`\epsilon`$. Along each radial line between them the map has a uniformly bounded derivative since the common part of the $`y_i`$ cancels. For $`0<r<\epsilon/2`$ the preimage of $`[x-r,x+r]`$ therefore has volume at least $`c_\epsilon r`$ by radial integration. The same argument uses the two directions when $`b=2`$. By the volume lower bound and continuity of the density,
```math
 g(x)\ge c'_\epsilon
 [F_*(x-a+\epsilon)-F_*(x-a+2\epsilon)]^b .
```
At $`x=na+y`$ the scaled negative log has upper limit at most $`bI(y-a+\epsilon)=I(y+\epsilon)`$. Send $`\epsilon`$ to zero. All estimates are uniform for $`y`$ in compact sets by the uniform probability limit and strict increase of $`I`$. Now take $`0\le y<a`$ and $`P(y)=\log I(y)-y/A`$. The scaling of $`I`$ gives the claimed periodicity.
