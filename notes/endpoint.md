# A source with rare bursts of symbol comparisons

**Proposed counterexample, 7 December 2026.** The source is nonstationary. It shows why the endpoint of one sufficient condition deserves separate treatment.

[Fill's Theorem 3.1 and Remark 3.2(f)](https://arxiv.org/pdf/1202.2601) concern the centered symbol cost of Quicksort. In the notation of the [symbol note](symbols.md), suppose only that

```math
\sum_k \sqrt{q_k}<\infty,\qquad q_k=\sum_{|w|=k}p_w^2.
```

For Poisson arrivals this implies convergence in $`L^2`$. **Draft claim.** There is a continuous binary source satisfying the displayed condition for which the centered costs divided by time, or by sample size, have infinite limsup almost surely under the standard nested input coupling. This does not contradict the stronger power condition in our positive result or Fill's fixed-size theorem.

## A burst at a single prefix level

Begin with ordinary independent fair bits. At a level with $`M=2^\ell`$ equally likely prefixes let $`B_M(t)`$ count comparisons internal to these prefixes in the first $`N(t)`$ arrivals. The same notation with a superscript $`d`$ means a deterministic sample size. For each fixed finite collection of positive $`s`$ values, as $`M\to\infty`$,

```math
B_M(s\sqrt M)\ \Longrightarrow\ P(s^2/2),
```

jointly, with $`P`$ a unit-rate Poisson process. The means converge as well. To see this, the $`M`$ bins have independent Poisson streams of rate $`1/M`$. Before the largest observation time the expected number of unordered triples in a common bin is $`O(M^{-1/2})`$. Without triples the count equals the number of bins whose second arrival has occurred, because sorting two records costs one comparison. For any interval $`(a,b]`$ of rescaled times, a given bin's second arrival falls in it with probability $`(b^2-a^2)/(2M)+O(M^{-3/2})`$. The multinomial generating function gives independent Poisson limits for disjoint intervals. The excess of the comparison count above the second-arrival count is bounded by three times the triple count, since $`\binom m2\le3\binom m3`$ for $`m\ge3`$.

The same conclusion holds for $`B_M^{\mathrm d}(\lfloor s\sqrt M\rfloor)`$ at deterministic sample sizes. Couple using the same keys and the independent Poisson clock. With probability tending to one the two sample sizes differ by at most $`M^{1/3}`$ at each of the finitely many times. The chance of any matching pair involving the band of these extra indices is $`O(M^{-1/6})`$ by a union bound. Other bins are unchanged and the extra singleton bins cost zero. Expectations converge directly by the pair and triple estimates, since their means are $`\binom n2/M`$ and $`\binom n3/M^2`$.

By the law of the iterated logarithm for sums of independent Poisson(1) variables,

```math
\limsup_{m\to\infty}\frac{P(m)-m}{\sqrt{2m}}=+\infty\quad\text{almost surely}.
```

Consequently for every $`j\ge1`$, with $`a_j=2^{-j}`$, there exists a **finite** grid $`G_j\subset\{\sqrt{2m}:m\in\mathbb N,\ m\ge1\}`$ such that

```math
\Pr\left(\max_{s\in G_j} a_j\frac{P(s^2/2)-s^2/2}{s}> 3j\right)>1-2^{-j-3}.
```

Only after this grid is fixed do we increase $`M`$. Take $`d_j=\lfloor a_j\sqrt M\rfloor`$. By finite-dimensional convergence and the open-set lower bound, for all sufficiently large $`M`$ the maximum of

```math
\frac{d_j}{t}\big(B_M(t)-\mathbb E B_M(t)\big),\qquad t=s\sqrt M,\ s\in G_j,
```

exceeds $`2j`$ with probability at least $`1-2^{-j-2}`$. The same holds in deterministic time, using the corresponding integer counts in the denominator and in the process. The two maxima need not occur at the same grid point.

## One source for all scales

Choose strictly increasing levels $`\ell_j`$ successively and put $`M_j=2^{\ell_j}`$. After fair bit number $`\ell_j`$ insert $`d_j=\lfloor a_j\sqrt{M_j}\rfloor`$ deterministic zero symbols in every word. The word order is unchanged. In particular every inserted symbol replicates exactly the cost at the associated fair-bit prefix level, regardless of later choices. The total cost is the ordinary fair-bit cost plus $`\sum_j d_j B_{M_j}`$ in either model. The required sum is bounded by $`\sum_{\ell\ge0}2^{-\ell/2}+\sum_j a_j`$. Infinitely many fair bits ensure a continuous source.

The following additional requirements can be met when choosing $`M_j`$.

1. Put the whole new grid beyond the previous grid and beyond time $`j`$. Impose the two burst estimates just obtained.
2. For the ordinary fair-bit cost and all **previous** added blocks together, require the centered, normalized cost at all new grid times to differ from its almost-sure limit by at most one with failure probability at most $`2^{-j}`$ in each model. For each fixed stage this is possible by [the positive result](symbols.md) applied to a source with finitely many inserted blocks. Equivalently one can use fair-bit convergence and finitely many single-level limits. All these processes use the same underlying fair bits.
3. If $`T`$ is the largest earlier grid time (or 1 initially), require $`T a_j/(2\sqrt{M_j})\le2^{-j}`$. Indeed, at every earlier observation $`t`$, this new block contributes at worst $`-td_j/(2M_j)`$ to the centered cost divided by $`t`$, because the uncentered cost is nonnegative and bounded by the pair count in expectation. This estimate holds in both models.

The random limits in step 2 stay bounded almost surely as the stage varies. Each extra level has limit $`Z_\ell`$ of $`L^2`$ norm $`\sigma/\sqrt{2^\ell}`$ by independence of the rank streams at that level, as in the symbol note. Thus $`\sum_j d_j\mathbb E|Z_{\ell_j}|\le\sigma\sum_j a_j<\infty`$. The discrete and continuous single-level limits agree, for instance by the same de-Poissonization with finitely many prefixes.

By the first Borel–Cantelli lemma, all but finitely many grids have a burst and the stated control of their preceding costs, in each model. At a burst point the centered later blocks in total contribute at least $`-\sum_{i>j}2^{-i}`$. Thus the total normalized limsup is infinite. All expectations and the centered decompositions at finite times are legitimate by the all-pairs bound and $`\sum_k q_k<\infty`$.

The argument uses only finite grids at each stage. It invokes no uniform-in-time approximation of a growing birthday process by a Poisson process. It leaves open a sharp criterion between the endpoint and power summability, in particular under additional regularity assumptions on the source.
