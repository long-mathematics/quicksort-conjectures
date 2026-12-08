# How much does the shape of the noise matter?

**Research draft, 8 December 2026.** These are proposed proofs for independent review. They address the [noise counterexamples and the uniform median-of-three question](smoothed.md). They require stable partitioning on distinct keys. No priority claim is intended.

## Results and scope

Take deterministic $`s_1,\ldots,s_n\in[0,1]`$ and independent noises $`\xi_i`$ of common density $`f\le\phi`$ on the real line. Write $`X_i=s_i+\xi_i`$. Every pivot compares to all other keys in its subproblem. As in [Fouz et al., §§1.1 and 5](https://link.springer.com/content/pdf/10.1007/s00453-011-9490-9.pdf), both strict sublists retain input order. The following claims concern partition comparisons. Finding a first-middle-last median costs at most constant extra work per pivot.

* **Unimodal noise, including log-concave noise.** Both first-pivot and first-middle-last median-of-three sorting satisfy the uniform-noise upper bound with $`d=1/\phi`$, with an absolute implied constant. For $`n\ge2`$ the bound is

```math
O\left(n\log n+\frac{n\phi}{1+\phi}\sqrt{n\phi}\right).
```

* **No shape restriction.** For each of first-pivot sorting and first-middle-last median-of-three sorting, the worst expected cost over inputs and common densities bounded by $`\phi`$ is

```math
\Theta\left(n\log n+\min\{n^2,n\sqrt{n\phi}\}\right).
```

  The lower bounds use [increasing shifts](#3-sharp-unrestricted-first-pivot-lower-bound) for first-pivot sorting and [two arms with ordered pairs](noise-median-lower.md) for median-of-three. In particular the classical order $`O_\phi(n^{3/2})`$ holds for **each fixed cap**, uniformly over densities obeying it. The constants in a comparison to the uniform-width formula cannot be made independent of the cap without more assumptions. These are supremum statements. Individual fixed densities may have smaller cost.
* **Uniform noise.** A deterministic comparison inequality below supplies the missing direction in the median-of-three sorting argument discussed in the [source audit](../audit/adaptive.md). It also carries first-pivot bounds for Hoare's Find to median-of-three, for any fixed target rank or the worst target after perturbation.

[Damerow et al. (2012)](https://doi.org/10.1145/2229163.2229174) give the uniform-noise Quicksort theorem. Their [§3.4](https://citeseerx.ist.psu.edu/document?doi=ed7751670835d7aadffba1a414fb906d62b2ef48&repid=rep1&type=pdf#page=14) treats unimodal noise for left-to-right maxima, while [§5](https://citeseerx.ist.psu.edu/document?doi=ed7751670835d7aadffba1a414fb906d62b2ef48&repid=rep1&type=pdf#page=22) treats sorting under uniform noise. The argument here separates a bound for records below a fixed threshold from the extra improvement obtained by integrating over the target.

## 1. A record bound without shape assumptions

Fix a real threshold $`y`$. Scan an initial segment of $`m`$ keys. A lower record for $`y`$ is a key below $`y`$ that exceeds every previous key below $`y`$. The first such key qualifies. Write $`M_i`$ for the running maximum below $`y`$, initially $`-\infty`$. The expected number of these records is at most

```math
O(1+\log(m+1)+\sqrt{m\phi}).
\tag{1}
```

The same bound holds from above by replacing $`X_i`$ with $`1-X_i`$. It also holds for ordinary left-to-right maxima by taking $`y\to\infty`$ with $`m`$ fixed.

**Freeze a raw threshold.** Charge the first observation separately. For each power of two $`t < m`$ consider positions $`t+1`$ through $`\min(2t,m)`$. From the first $`t`$ observations define

```math
q=y-1,\qquad R=\max\{\xi_i:i\le t,\ \xi_i\le q\},
```

using $`-\infty`$ for the empty set. If finite, $`R\le M_t`$ almost surely, since every raw value at most $`q`$ yields a shifted value at most $`y`$, with equality a null event. The expected number of new indices in the block with $`R < \xi_i\le q`$ is at most $`t/(t+1)`$. Indeed, in the sample of the first $`t`$ raw values and the given new index, the new index must be the largest eligible one. Exchangeability bounds that probability by $`1/(t+1)`$ even when no value qualifies. No exchangeability of the shifted keys is needed.

**Charge movement in two intervals.** All other new lower records must lie in

```math
B=[R,R+1]\cup[q,y],
```

omitting the first interval for an infinite negative $`R`$. This follows from $`R\le M_t`$ for raw values at most $`R`$, and from nonnegative shifts for raw values above $`q`$. The set $`B`$ is frozen throughout the block, with length at most two. Define $`A(z)`$ as the length of $`B\cap(-\infty,z]`$.

Given the past up to $`i-1`$, let $`p_i`$ be the conditional probability of a new lower record in $`B`$. For $`E=B\cap(M_{i-1},y)`$ and $`f_i(x)=f(x-s_i)`$ we have $`p_i=\int_E f_i`$. If $`X_i=x\in E`$, the increase of $`A(M_i)`$ is at least $`\phi^{-1}\int_{E\cap(-\infty,x]} f_i(v)\,dv`$, by the density cap. Thus the conditional expected increase is at least

```math
\frac1\phi\int_E f_i(x)\int_{E\cap(-\infty,x]} f_i(v)\,dv\,dx
=\frac{p_i^2}{2\phi}.
```

All other changes are nonnegative. Summing within the block gives $`\sum_i\mathbb E p_i^2\le4\phi`$ and hence $`\sum_i\mathbb E p_i\le2\sqrt{t\phi}`$ by Cauchy–Schwarz. This may double-count some raw exceedances, which is harmless for an upper bound. Adding over doubling blocks proves (1). No bounded support or moment assumption was used.

## 2. Common target mass and the shape improvement

For any deterministic input define the common subdensity and its missing mass by

```math
g(x)=\min_{1\le i\le n} f_i(x),\qquad \delta=1-\int_{\mathbb R}g(x)\,dx .
```

The first-pivot comparison count $`C`$ satisfies

```math
\mathbb E C=O\big(n\log n+n\delta\sqrt{n\phi}\big).
\tag{2}
```

To see this, charge every comparison to the nonpivot key at some input position $`j`$. Earlier position $`i < j`$ compares to it exactly if no position before $`i`$ has value strictly between the two values. Indeed the first pivot in an inclusive interval of ranks either compares its endpoints or separates them. Given $`X_j=y`$, the contributing earlier positions are precisely lower records for $`y`$ and the analogous upper records among $`X_1,\ldots,X_{j-1}`$. For the part of the target density $`f_j-g`$, use (1) in both directions multiplied by its mass $`\delta`$.

For the common part $`g`$, condition on $`X_i=x`$ and integrate over $`y>x`$. The contribution is bounded by

```math
\int_x^\infty g(y)\left(1-\int_x^y g(v)\,dv\right)^{i-1}dy
\le\int_0^1(1-u)^{i-1}du=1/i.
```

This uses independence and the common lower bound on every earlier density. The antiderivative works also where $`g`$ vanishes. The other orientation gives another $`1/i`$. Integrating over $`x`$ and summing over $`i < j`$ gives $`O(\log n)`$ per target, proving (2).

For a unimodal density the sets $`\{x:f(x)>h\}`$ are intervals up to null sets. At height $`h>0`$ the intersection of their translates by the $`s_i`$ loses length at most $`\max_i s_i-\min_i s_i\le1`$ from the original interval. Integrating from zero to $`\phi`$ by the layer-cake formula proves $`\delta\le\min(1,\phi)`$. Since $`\min(1,\phi)\le2\phi/(1+\phi)`$, (2) gives the asserted shape bound. In particular this applies to log-concave densities. The same proof gives $`\delta\le\min(1,k\phi)`$ when almost every superlevel set is a union of at most $`k`$ intervals. For a density of bounded variation, another bound is $`\delta\le\min(1,\mathrm{Var}_{\mathbb R}(f))`$, where Var denotes total variation of the function. Indeed the oscillation at $`x`$ among all shifts is at most the variation on $`[x-1,x]`$, whose integral is bounded by total variation by Tonelli.

## 3. Sharp unrestricted first-pivot lower bound

Take $`\delta\le1`$ in (2) and use the deterministic quadratic ceiling. The $`n\log n`$ lower bound holds for every full Quicksort tree by its total depth. For the remaining term it suffices to treat $`n\phi\ge1`$. Use $`s_i=i/n`$ and let

```math
M=\left\lceil4\sqrt{n/\phi}\right\rceil,\qquad w=\frac1{M\phi}.
```

Put density $`\phi`$ on each of the $`M`$ intervals $`[3b,3b+w]`$, $`b=0,\ldots,M-1`$. The total mass is one and $`w\le1/(4\sqrt{n\phi})\le1/4`$. The labels of different input records are independent uniform choices from the $`M`$ bands.

For $`i\le n/4`$ and $`j\ge3n/4`$, a label match has probability $`1/M`$. Conditional on that match, the probability of a matching label in the last $`\lfloor nw\rfloor`$ positions before $`i`$, or as many as exist, is at most

```math
\frac{nw}{M}=\frac{n}{M^2\phi}\le\frac1{16}.
```

This also covers $`M=1`$ because the set of previous positions being checked is then empty. Earlier keys of the same label are strictly smaller than $`X_i`$, while $`X_j>X_i`$ and other labels cannot lie between them. Consequently each selected pair compares with probability at least $`15/(16M)`$. Summing gives $`\Omega(n^2/M)=\Omega(\min\{n^2,n\sqrt{n\phi}\})`$. This completes the unrestricted first-pivot proof.

## 4. Endpoint domination for sorting and selection

Let $`x`$ be any fixed list of distinct keys and $`x^{\rm rev}`$ its reversal. Write $`C_1,F_1(\cdot,k)`$ for the partition comparison counts of stable first-pivot sorting and stable first-pivot Find at rank $`k`$. Use subscript $`P`$ for any rule choosing a pivot whose value lies between the first and last current values, inclusive. A first-middle-last median has this property. So does the median of the endpoints and an arbitrary third current key. The rule may even inspect the full input if one counts only the subsequent partition comparisons.

```math
\begin{aligned}
C_P(x)&\le C_1(x)+C_1(x^{\rm rev}),\\[3pt]
F_P(x,k)&\le F_1(x,k)+F_1(x^{\rm rev},k).
\end{aligned}
\tag{3}
```

**Proof for sorting.** Charge each comparison to its nonpivot key $`y`$. In the current subproblem with pivot $`p < y`$, choose an endpoint $`e\le p`$. For $`p>y`$ choose an endpoint $`e\ge p`$. This endpoint is permanently removed from the child containing $`y`$. Consequently successive charges for the same $`y`$ use distinct endpoints.

The current subproblem is the original list restricted to a contiguous interval of ranks. If $`e`$ is the first current key, all keys preceding it in the original input lie outside this interval. Thus $`e`$ as a first pivot compares to the nonpivot $`y`$ in ordinary first-pivot sorting of $`x`$. For the last current key use first-pivot sorting of $`x^{\rm rev}`$. The image comparison specifies its nonpivot key, its pivot endpoint and its orientation, so no two charges share an image. This proves the first inequality.

**Proof for Find.** Fix the key $`y`$ of rank $`k`$. At each partition on its search path make the same endpoint choice. When $`p=y`$, choose either endpoint. For first-pivot Find in the corresponding orientation, the search for $`y`$ must retain the entire current rank interval until it reaches $`e`$. Every earlier pivot is outside the interval and cannot terminate the search. Hence its partition at $`e`$ costs at least the size of the current interval minus one. Each selected endpoint disappears before the next step of the original path. The charges are therefore distinct within each orientation, proving the second inequality. Taking maxima over $`k`$ on the left costs at most the sum of the two separate maxima on the right.

**Consequences.** Reversing the input under i.i.d. perturbations is equivalent in law to reversing its deterministic shifts and adding fresh noise. Therefore every worst-input upper bound for the first-pivot counts transfers with factor at most two. In particular the [uniform-width sorting bound](https://doi.org/10.1145/2229163.2229174) gives $`O(n\log n+(n/(1+d))\sqrt{n/d})`$ for median-of-three. The same proof transfers [Fouz et al., Theorems 2.1 and 3.1](https://link.springer.com/content/pdf/10.1007/s00453-011-9490-9.pdf#page=8), giving $`O(n+(n/(1+d))\sqrt{n/d})`$ for worst-rank median-of-three Find under uniform noise for $`d\ge1/n`$, and a linear bound for median selection for each fixed $`d>2`$. This supplies an independent upper-bound argument despite the discrepancy between §5 and the order symbol printed in Corollary 5.2.

The [exhaustive test](../code/noise_domination.py) checks (3) for every permutation through size eight and every target rank. It maximizes separately over all admissible pivot choices at each recursive call, allowing different choices for different objectives. Reproduce the [saved counts](../results/noise-domination.txt) with

```sh
python3 code/noise_domination.py
```

The test checks deterministic comparisons, not probability estimates. In-place rules that scramble the sublists, rules with pivots outside the two endpoint values, and algorithms charging a nonconstant search cost for the pivot require separate analysis. The [band construction](smoothed.md#first-middle-last-median-of-three) demonstrates superlinear cost in a regime where the unrestricted transfer of the uniform formula would predict $`O(n\log n)`$. The [matching lower bound for the actual middle position](noise-median-lower.md) gives the same sharp worst-case order as in §3.
