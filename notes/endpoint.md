# A source with rare bursts of symbol comparisons

**Proposed counterexample, 7 December 2026.** The symbols are independent but their distributions vary with position. See the [joint proof audit](../audit/symbols.md).

[Fill's Theorem 3.1 and Remark 3.2(f)](https://arxiv.org/pdf/1202.2601) concern the centered symbol cost of Quicksort. In the notation of the [symbol note](symbols.md), suppose only that

```math
\sum_k \sqrt{q_k} < \infty,\qquad q_k=\sum_{|w|=k}p_w^2.
```

For Poisson arrivals this implies convergence in $`L^2`$. **Draft claim.** There is a continuous binary source satisfying the displayed condition for which the centered costs divided by time, or by sample size, have infinite limsup almost surely under the standard nested input coupling. In symbols, under this one coupling,

```math
\limsup_{t\to\infty}\frac{S(t)-\mathbb E S(t)}{t}
=\limsup_{n\to\infty}\frac{S_n-\mathbb E S_n}{n}
=+\infty\quad\text{almost surely}.
```

The first assertion is compatible with convergence in $`L^2`$ at deterministic times. Neither the positive result in the symbol note nor [Fill's fixed-size Theorem 4.1](https://arxiv.org/pdf/1202.2601#page=14) applies to the construction.

## A burst at a single prefix level

Begin with ordinary independent fair bits. At a level with $`M=2^\ell`$ equally likely prefixes let $`B_M(t)`$ count comparisons internal to these prefixes in the first $`N(t)`$ arrivals. The same notation with a superscript $`d`$ means a deterministic sample size. For each fixed finite collection of positive $`s`$ values, as $`M\to\infty`$,

```math
B_M(s\sqrt M)\ \Longrightarrow\ P(s^2/2),
```

jointly, with $`P`$ a unit-rate Poisson process. The means converge as well. To see this, the $`M`$ bins have independent Poisson streams of rate $`1/M`$. Before the largest observation time the expected number of unordered triples in a common bin is $`O(M^{-1/2})`$. Without triples the count equals the number of bins whose second arrival has occurred, because sorting two records costs one comparison. For any interval $`(a,b]`$ of rescaled times, a given bin's second arrival falls in it with probability $`(b^2-a^2)/(2M)+O(M^{-3/2})`$. The multinomial generating function gives independent Poisson limits for disjoint intervals. The excess of the comparison count above the second-arrival count is bounded by three times the triple count, since $`\binom m2\le3\binom m3`$ for $`m\ge3`$.

The same conclusion holds for $`B_M^{\mathrm d}(\lfloor s\sqrt M\rfloor)`$ at deterministic sample sizes. Couple using the same keys and the independent Poisson clock. With probability tending to one the two sample sizes differ by at most $`M^{1/3}`$ at each of the finitely many times. For each observation the deterministic band of indices within $`M^{1/3}+1`$ of $`\lfloor s\sqrt M\rfloor`$ has size $`O(M^{1/3})`$. There are $`O(\sqrt M)`$ potential partners through the largest enlarged observation and each pair matches with probability $`1/M`$. Thus the chance of any matching pair involving the band is $`O(M^{-1/6})`$ by a union bound. Other bins are unchanged and the extra singleton bins cost zero. Expectations converge directly by the pair and triple estimates, since their means are $`\binom n2/M`$ and $`\binom n3/M^2`$.

By the law of the iterated logarithm for sums of independent Poisson(1) variables,

```math
\limsup_{m\to\infty}\frac{P(m)-m}{\sqrt{2m}}=+\infty\quad\text{almost surely}.
```

Consequently for every $`j\ge1`$, with $`a_j=2^{-j}`$, there exists a **finite** grid $`G_j\subset\{\sqrt{2m}:m\in\mathbb N,\ m\ge1\}`$ such that

```math
\Pr\left(\max_{s\in G_j} a_j\frac{P(s^2/2)-s^2/2}{s}> 3j\right)>1-2^{-j-3}.
```

Indeed the events for grids with $`1\le m\le R`$ increase to an event of probability one as $`R\to\infty`$. Only after this grid is fixed do we increase $`M`$. Take $`d_j=\lfloor a_j\sqrt M\rfloor`$. By finite-dimensional convergence and the open-set lower bound, for all sufficiently large $`M`$ the maximum of

```math
\frac{d_j}{t}\big(B_M(t)-\mathbb E B_M(t)\big),\qquad t=s\sqrt M,\ s\in G_j,
```

exceeds $`2j`$ with probability at least $`1-2^{-j-2}`$. Indeed $`d_j/t\to a_j/s`$ at each grid point and the centered vector converges in law by convergence of the means. The limiting event with threshold $`2j`$ contains the event with threshold $`3j`$. The same holds in deterministic time, using the corresponding integer counts in the denominator and in the process. The two maxima need not occur at the same grid point.

## One source for all scales

Choose deterministic, strictly increasing levels $`\ell_j\ge j^2`$ successively and put $`M_j=2^{\ell_j}`$. After fair bit number $`\ell_j`$ insert $`d_j=\lfloor a_j\sqrt{M_j}\rfloor`$ deterministic zero symbols in every word. The word order is unchanged. In particular every inserted symbol replicates exactly the cost at the associated fair-bit prefix level, regardless of later choices. The total cost is the ordinary fair-bit cost plus $`\sum_j d_j B_{M_j}`$ in either model. The required sum is bounded by $`\sum_{\ell\ge0}2^{-\ell/2}+\sum_j a_j`$. Infinitely many fair bits ensure a continuous source. In contrast, for any fixed $`0 < \alpha < 1/2`$ the new block contributes $`d_j M_j^{-\alpha}\ge 2^{-j-1}M_j^{1/2-\alpha}`$ to the power sum for large $`j`$. These contributions tend to infinity because $`\ell_j\ge j^2`$.

All choices use unconditional probabilities, before any keys are drawn. We always couple the sources by inserting deterministic symbols into the same stream of fair words. Adding a future block preserves all previous costs in this decomposition, even though it changes the physical positions of subsequent fair bits.

The following additional requirements can be met when choosing $`M_j`$.

1. Put both the new times and the corresponding rounded sample sizes beyond the entire previous grid and beyond $`j`$. Impose the two burst estimates just obtained.
2. For the ordinary fair-bit cost and all **previous** added blocks together, require the centered, normalized cost at all new grid times to differ from its almost-sure limit by at most one with failure probability at most $`2^{-j}`$ in each model. For each fixed stage this is possible by [the positive result](symbols.md) applied to a source with finitely many inserted blocks. Equivalently one can use fair-bit convergence and finitely many single-level limits. Indeed the probability of any deviation above one beyond a deterministic threshold tends to zero as that threshold grows, and the smallest new observation tends to infinity with $`M_j`$.
3. If $`T`$ is the largest earlier grid time (or 1 initially), require $`T a_j/(2\sqrt{M_j})\le2^{-j}`$. Indeed, at every earlier observation $`t`$, this new block contributes at worst $`-td_j/(2M_j)`$ to the centered cost divided by $`t`$, because the uncentered cost is nonnegative and bounded by the pair count in expectation. In discrete time the corresponding bound is $`-(n-1)d_j/(2M_j)`$ since the expected number of matching pairs equals $`\binom n2/M_j`$. Take $`T`$ to dominate the rounded counts as well.

The random limits in step 2 stay bounded almost surely as the stage varies. Each extra level has limit $`Z_\ell`$ of $`L^2`$ norm $`\sigma/\sqrt{2^\ell}`$ by independence of the rank streams at that level, as in the symbol note. Thus $`\sum_j d_j\mathbb E|Z_{\ell_j}|\le\sigma\sum_j a_j < \infty`$. The discrete and continuous single-level limits agree, for instance by the same de-Poissonization with finitely many prefixes.

The union of the two burst failures and the two preceding-cost failures at stage $`j`$ has probability at most $`2(2^{-j-2}+2^{-j})`$. By the first Borel–Cantelli lemma, all but finitely many grids have a burst and the stated control of their preceding costs in each model. This uses no independence across levels or between the two models. At a burst point the centered later blocks in total contribute at least $`-\sum_{i>j}2^{-i}`$. If $`R`$ is an almost surely finite upper bound on the absolute values of the preceding limits, the total centered cost divided by time or sample size is thus at least $`2j-R-1-2^{-j}`$ at the respective burst point. Both limsups are infinite. All expectations and the centered decompositions at finite times are legitimate by the all-pairs bound and $`\sum_k q_k < \infty`$.

The argument uses only finite grids at each stage. It invokes no uniform-in-time approximation of a growing birthday process by a Poisson process. The [weighted test and stronger counterexamples](symbol-progress.md) address sharpness within a family of sufficient conditions. A characterization of individual sources remains open.
