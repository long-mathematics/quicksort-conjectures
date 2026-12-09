# Finite arrays, symbol costs and first-pivot mixtures

**9 December 2026.** These arguments concern ordinary random-pivot Quicksort on distinct keys unless the split rule is stated explicitly. Bounds that use the limiting density or its saddle estimates refer to the [shape manuscript](../papers/shape/main.tex), which awaits independent review.

## Where the finite right tail loses the limiting approximation

Write $`C_n`$ for the comparisons, $`\mu_n=\mathbb E C_n`$, $`Y_n=(C_n-\mu_n)/n`$, and $`f`$ for the density of the limit $`Z`$. For every fixed $`0<\alpha<1/2`$,
```math
 \lim_{n\to\infty}\frac{\log\Pr(C_n\ge\alpha n^2)}{n\log n}
   =-\left(1-\sqrt{1-2\alpha}\right).                                      \tag{1}
```
The limiting right tail at the corresponding argument has logarithmic rate $`-\alpha`$ on the same scale. [Janson, Theorem 1.1](https://arxiv.org/abs/1508.07230)

To prove (1), regard $`C_n`$ as the sum of the internal depths of the binary search tree, with root depth zero. If its largest depth is $`h`$, one path uses depths $`0,\ldots,h`$ and each remaining depth is at most $`h`$. Hence $`C_n\le nh-h(h+1)/2`$. Conversely, prescribing that the first $`h`$ pivots in the surviving subarray are its smallest keys forces at least $`nh-h(h+1)/2`$ comparisons. This event has probability $`(n-h)!/n!`$.

Write $`H`$ for the largest depth and $`H_n^{(1)}=\sum_{k=1}^n 1/k`$. Assign independent continuous uniform priorities to the ordered ranks. For the ancestors on the left of a fixed target rank $`j`$, each ancestor must have the lowest priority between itself and $`j`$. Omitting the target gives an upper bound by the record minima read outwards from its left neighbor. The right side obeys the same bound. These two upper bounds use disjoint lists of priorities and are independent. Within a list of length $`m`$ the successive relative ranks are independent, uniform on $`1,\ldots,k`$ at step $`k`$. Thus the record indicators have means $`1/k`$ and are independent. The depth's exponential moment at $`t\ge0`$ is bounded by $`\exp[2H_n^{(1)}(e^t-1)]`$. Taking a union over targets and setting $`e^t=h/(2H_n^{(1)})`$ yields, for real $`h\ge2H_n^{(1)}`$,
```math
 \Pr(H\ge h)\le n\left(\frac{2eH_n^{(1)}}{h}\right)^h.                     \tag{2}
```
For $`d=1-\sqrt{1-2\alpha}`$ the deterministic bound requires $`H\ge dn`$. Equation (2) gives the upper rate $`-d`$. Taking $`h=\lceil dn\rceil+O_\alpha(1)`$ with a sufficiently large positive additive constant makes the prescribed path contribute at least $`\alpha n^2`$ since $`1-d>0`$. Its log probability is $`-dn\log n+O_\alpha(n)`$. This proves (1). [McDiarmid and Hayward, Theorem 1](https://webdocs.cs.ualberta.ca/~hayward/papers/qsortjalg.pdf) gives large-deviation estimates for relative deviations from the mean at most one.

There is also a moving range of failure. If $`x=x_n\le n/2`$ and $`x\log n/(n\log\log n)\to\infty`$, then
```math
 \frac{\Pr(Y_n\ge x)}{\Pr(Z\ge x)}\longrightarrow0,\qquad
 \frac{n\Pr(Y_n=x)}{f(x)}\longrightarrow0                                   \tag{3}
```
with the second statement applying at lattice points. Indeed the event requires $`H\ge h=n(1-\sqrt{1-2x/n})\ge x+x^2/(2n)`$ since $`\mu_n\ge0`$. Here $`x\le h\le2x`$ and $`\log x\sim\log n`$. The bound (2) gives log probability at most
```math
 -x\log x-\frac{x^2}{2n}\log x+O(x\log\log n+\log n).
```
The [right-tail equivalents](../papers/shape/rightrefine.tex) give logarithms $`-x\log x+O(x\log\log x)`$ for both denominators in (3). The additional negative term dominates the errors and the factor $`n`$ in the mass comparison. This argument applies to any sequence in the stated range. The first breakdown lies between the sufficient ranges for [tail probabilities](rare-tails.md) or [lattice masses](deviations.md) and these obstructions.

## A necessary probability scale on the left

If the strict left-tail ratio converges uniformly to one at all real thresholds with $`\Pr(Z<-x)\ge e^{-A_n}`$ and $`x\ge0`$, then $`A_n=o(n)`$. The same holds for the weak finite-tail version. Put $`b=2-1/\log 2`$. By the [left saddle theorem](../papers/shape/dual.tex), $`-\log T(x)\asymp e^{x/b}`$ and $`-(\log T)'(x)=f(-x)/T(x)\sim I'(x)\asymp e^{x/b}`$ for $`T(x)=\Pr(Z<-x)`$. These comparisons follow from the positive continuous periodic profiles for $`I`$ and $`I'`$. On any subsequence with $`A_n\ge \eta n`$ for fixed $`\eta>0`$, choose a fixed $`B`$ large enough that $`-\log T(x)\le\eta n`$ on a full cell of the finite lattice within $`2/n`$ of $`b\log n-B`$. Inside this cell take two points separated by $`1/(2n)`$. The finite tail is constant, while the ratio of the two limiting tails is bounded below by a constant strictly larger than one, by integrating the hazard bound there. Hence uniform relative approximation fails. The sufficient left-tail scale currently in the repository is $`A_n=o(n^{1/5}(\log n)^{2/5})`$. The lattice argument concerns tail probabilities evaluated at all real thresholds.

## A convergent symbol source outside the iterated-logarithm test

For a binary source let $`q_k`$ be the collision probability at prefix length $`k`$ and $`L(q)=\sqrt{\log(e+\log(1/q))}`$. The [weighted test](symbol-progress.md) proves almost-sure convergence of normalized centered symbol cost when $`\sum_k\sqrt{q_k}L(q_k)<\infty`$. There is a continuous binary source with convergence at deterministic sizes and on a Poisson clock, for which
```math
 \sum_k\sqrt{q_k}<\infty,\qquad \sum_k\sqrt{q_k}L(q_k)=\infty.                \tag{4}
```
Combined with the [divergent examples](symbol-progress.md#1-an-iterated-logarithm-test), this gives both behaviors outside the weighted sufficient condition. The new example allows dependence between emitted symbols.

Generate independent fair source bits. For each integer $`j\ge3`$, a key beginning with $`1^j0`$ is given $`d_j=\lfloor 1/(p_j j(\log j)^{3/2})\rfloor`$ additional zero bits immediately after this prefix, where $`p_j=2^{-j-1}`$. For smaller $`j`$ let $`d_j=0`$. The exceptional all-ones key has probability zero. This injective encoding preserves order. Two keys in different such cylinders have the same first distinguishing position as before. Within cylinder $`j`$, exactly $`d_j`$ additional symbols are examined at each key comparison. The internal key comparisons within a fixed rank interval are the comparisons of its subsequence sorted alone. Thus the added symbol cost is exactly $`\sum_j d_jK_{j,n}`$, where $`K_{j,n}`$ is the ordinary key cost within cylinder $`j`$.

At level $`k`$ the all-ones prefix has mass $`2^{-k}`$. Each cylinder with $`j<k`$ occupies $`2^{(k-j-1-d_j)_+}`$ equal subprefixes. Bounding a square root of a sum by the sum of square roots and summing over $`k`$ gives $`\sum_k\sqrt{q_k}\le2+\sum_j p_j(d_j+C)<\infty`$. On the last quarter of cylinder $`j`$'s delay, $`q_k\ge p_j^2`$. These ranges are disjoint for large $`j`$ since $`d_{j+1}/d_j\to2`$. We have $`q_k\to0`$ by the previous summability bound, and $`\sqrt{q}L(q)`$ increases with $`q`$ near zero. The contribution is therefore at least a constant times $`d_jp_j\sqrt{\log j}`$, of order $`1/(j\log j)`$. This proves (4).

Under a rate-one Poisson clock, cylinder $`j`$ is an ordinary Quicksort stream of rate $`p_j`$. For a single rate-one stream with cost $`K(t)`$, one has $`\mathbb E\sup_{t>0}|K(t)-\mathbb EK(t)|/t<\infty`$. For $`t\ge1`$ this follows from the [one-level maximal estimate](symbol-progress.md#1-an-iterated-logarithm-test) with $`q=1`$ and the integrable one-level limit. For $`t<1`$ use monotonicity on dyadic intervals $`[r,2r]`$ and $`\mathbb E K(2r)\le(2r)^2/2`$ from the expected number of pairs. The resulting $`O(r)`$ bounds sum. Rescaling time bounds the expected supremum of the normalized centered cost for cylinder $`j`$ by $`Cp_j`$. Since $`\sum d_jp_j<\infty`$, the weighted sum of these suprema is almost surely finite. The ordinary one-level almost-sure limits and dominated convergence for the series give the almost-sure limit of the added normalized centered cost. The unmodified fair-bit cost converges by the weighted test.

For deterministic sizes, write $`a(n)`$ for the mean of the added cost. The next key falls in cylinder $`j`$ with probability $`p_j`$ and incurs mean at most $`2H_{n+1}^{(1)}`$ there by the ordinary random-insertion formula. Thus $`0\le a(n+1)-a(n)\le 2H_{n+1}^{(1)}\sum_j d_jp_j`$. If $`N(t)`$ is Poisson with mean $`t`$, this gives $`|\mathbb E a(N(t))-a(\lfloor t\rfloor)|=O(\sqrt t\log(t+2))`$ by Cauchy–Schwarz and the bound $`\log(N(t)+t+2)\le\log(t+2)+N(t)/(t+2)`$. At the $`n`$th arrival $`\tau_n=n+O(\sqrt{n\log\log n})`$ almost surely. The same increment bound gives $`|a(n)-a(\lfloor\tau_n\rfloor)|=o(n)`$, and $`\tau_n/n\to1`$. Evaluating the Poissonized conclusion at the arrival times proves deterministic-size convergence. The full criterion for an individual source, the fair-bit limit-variance closed form and residual limits for biased and dependent symbols remain open. [Fill, Remark 3.2(f)](https://arxiv.org/abs/1202.2601) · [Fair-bit residual](symbol-progress.md#2-the-fixed-size-fair-bit-residual) · [Variance series](symbols.md#fair-bits)

## Which sampled ranks reproduce ordinary Quicksort?

Sample $`k`$ keys at the first pivot, give sampled rank $`j`$ probability $`p_j`$ for $`1\le j\le k`$, and use ordinary pivots thereafter. All costs use ordinary centering. Its limiting law equals the ordinary one if and only if
```math
 p_j+p_{k+1-j}=2/k\quad\text{for every }j .
```
In particular the familiar median-first/extreme-first weights are unique among symmetric rank choices. [First-pivot mixture](../research/limiting-densities/first-pivot-mixture.md)

The root density is the Bernstein polynomial $`Q(u)=k\sum_{j=1}^k p_j {k-1\choose j-1}u^{j-1}(1-u)^{k-j}`$. Child exchangeability makes only $`Q_s(u)=(Q(u)+Q(1-u))/2`$ observable. Let $`P=Q_s-1`$. For positive tilt $`t`$, the difference of the candidate transform and the ordinary one, divided by the ordinary transform, equals $`\int_0^{t/2} P(v/t)m W_t(v)\,dv`$, with the [real split kernel](../papers/shape/main.tex) used above in the [Poisson-factor proof](limit-law.md#5-poisson-convolution-factors). If $`P`$ is nonzero, write $`P(u)=a u^r+O(u^{r+1})`$ at zero with $`a\ne0`$. For fixed $`z\ge0`$, $`W_t(z/m)\to e^{-z}`$ by the [real split expansion](../papers/shape/rightrefine.tex). On $`0\le v\le1`$ the kernel has $`W_t(v)\le e^{-.52mv}`$, and on $`1\le v\le t/2`$ it has $`W_t(v)\le e^{-.52m}`$. After substitution $`z=mv`$, the first region is dominated, after multiplication by $`(mt)^r`$, by $`Cz^re^{-.52z}`$. The second region contributes $`O((mt)^{r+1}e^{-.52m})`$. Thus the multiplied difference tends to $`a r!\ne0`$. Equality of the laws forces $`Q_s\equiv1`$. Bernstein coefficients of this degree are unique, giving the displayed condition, and $`Q_s\equiv1`$ is sufficient by conditioning. A simpler familiar distribution for either component remains unidentified.

## Remaining limiting-density questions

For Yaroslavskiy's dual-pivot comparison count the [Dirichlet fixed point](https://arxiv.org/abs/1304.0988) has a toll depending on the ordered child sizes. The [dual-pivot tail draft](../research/limiting-densities/dual-pivot/dual-pivot-tail-results.md) gives a sharp double-logarithmic left probability tail and $`-\log\Pr(X\ge x)=x\log x+x\log\log x+O(x)`$ on the right. Its proposed variance continuation requires finite inequalities still awaiting certification. Neither these tail results nor first-pivot rank identifiability settles global unimodality or log-concavity for that law.

For ordinary Quicksort, [independent factors](limit-law.md#5-poisson-convolution-factors) and [an averaged far-left curvature sign](asymmetry.md#a-left-tail-bound-on-intervals-of-decreasing-log-curvature) extend the [existing shape results](../papers/shape/main.tex). The growth of the excess derivative sign changes and global monotonicity of the negative log curvature remain open. The [symmetric beta interval](beta-one-to-two.md), [asymmetric beta family](asymmetric-beta.md) and [Quickselect density](../research/limiting-densities/quickselect/) have different recursions and their own shape questions.

## Status of the remaining conjectures

| Family | What the proofs settle | What remains open |
|---|---|---|
| Symmetric finite beta splits | A [unique global maximum and negative curvature on an interval of mass above 97.45%](beta-interior-window.md) for every real shape from 1 to 2. Both endpoints and their neighborhoods have strict global log-concavity. The [largest log-concave parameter](critical-saddle.md) is known. | For intermediate parameters from 1 to 2 the central certificate and the common tails still leave spatial gaps. For all shapes below the largest log-concave parameter, an earlier loss and return remains possible. The [zero-parameter limiting law](beta-zero-window.md) also lacks a global curvature sign. |
| Asymmetric and higher-arity splits | The [near-balanced concentration limits](concentration-modes.md) have one nondegenerate peak at every arity, strict negative log curvature at arity at least three, and a finite number of binary curvature transitions. | The binary concentration transition count and locations, the [finite asymmetric phase diagram](asymmetric-beta.md) including the [line with one shape fixed at 1](beta-one-line.md), and peak counts for finite Dirichlet splits. The [geometric-peak model](geometric-peaks.md) has a separate transition question. |
| Ordinary density | [Different independent summands](limit-law.md#5-poisson-convolution-factors) exist. The derivative zero counts through order eight and [unbounded excess](sign-changes.md) are established in the drafts. | The growth of the excess with order, uniform zero isolation in the order, and the global sign of the [third log-density derivative](asymmetry.md). |
| Finite arrays and symbols | The right macroscopic rate, left lattice obstruction and convergent source outside the iterated-logarithm test are proved above. | The exact first breakdown for relative tail or lattice-mass approximation, and a necessary and sufficient criterion for convergence for an individual symbol source. |
| Adaptive pivots and multiway algorithms | The [conjectured distributional rates](multipivot-leaf-thresholds.md) hold through 25 pivots and can fail for some elementary sorter from 57 onward. The [online repeated-key result](online-multiway-equal-keys.md) gives the optimal leading entropy coefficient in its model. | The same rates at 26–56 pivots, the proposed refined mean at five and six pivots, and the independence needed for [depth-first traversal skipping singleton draws and largest-first on arbitrary inputs](pivot-progress.md). |
| Quickselect and dual-pivot Quicksort | [Every nonmedian interior Quickselect target](../research/limiting-densities/quickselect/nonmedian-corner.md) yields an upward derivative jump within the positive support. First-pivot rank mixtures reproducing the ordinary law are classified above. | Median Quickselect log-concavity, Quickselect unimodality across targets, and [Yaroslavskiy dual-pivot global density shape](../research/limiting-densities/dual-pivot/dual-pivot-tail-results.md). |
