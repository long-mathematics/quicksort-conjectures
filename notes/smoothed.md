# Bounded density does not control the shape of additive noise

**Research draft, 7 December 2026.** Two proposed counterexamples to the unrestricted density conjecture and a further obstruction for median-of-three, for review.

## Source and scope

[Fouz, Kufleitner, Manthey and Zeini Jahromi, Algorithmica 62 (2012), §§1.1–1.2, 3 and 7](https://link.springer.com/content/pdf/10.1007/s00453-011-9490-9.pdf) ([preprint](https://arxiv.org/pdf/0904.3898)) consider deterministic inputs $`s_i\in[0,1]`$ with independent additive noise. The classic algorithm takes the first pivot and preserves the order in each strict sublist. Section 1.1 allows the noise width to depend on the input length. The final conjecture asks whether all upper bounds for uniform noise on $`[0,d]`$ transfer to an arbitrary common noise density bounded by $`\phi`$, on setting $`d=1/\phi`$. The published conclusion explicitly allows growing $`d`$. For the underlying uniform-noise Quicksort theorem see [Damerow et al., ACM Transactions on Algorithms 8 (2012)](https://doi.org/10.1145/2229163.2229174).

I found no later resolution of that precise statement in searches for the paper title, arbitrary additive noise, bounded densities and smoothed Quicksort. The constructions below use independent draws from **one common density** per instance. No restriction on the diameter or connectedness of its support is assumed.

## First-pivot Quicksort

Take $`n=r^3`$ for integers $`r\ge 4`$, $`s_i=i/n`$ and $`\phi=1/r`$. Put density $`1/r`$ on each of the $`r^2`$ disjoint intervals

```math
[3b,3b+1/r],\qquad b=0,1,\ldots,r^2-1,
```

and zero elsewhere. The total mass is one. The interval labels are independent uniform draws. The shifted values of different labels remain separated and ordered by label.

Choose $`i\le n/4`$ and $`j\ge 3n/4`$. They have the same label with probability $`1/r^2`$. Conditional on that event, the probability that none of the at most $`r^2`$ positions immediately preceding $`i`$ has their label is at least $`(1-1/r^2)^{r^2}\ge 1/4`$. Every still earlier record of this label is smaller than the shifted value at $`i`$, because its deterministic shift trails by more than the noise interval width. The shifted value at $`j`$ exceeds that at $`i`$. No other label can fall between them.

Thus no record preceding $`i`$ has value between these two. They stay together until $`i`$ becomes pivot and compares with $`j`$. Summing over these pairs gives

```math
\mathbb E C_n=\Omega(n^2/r^2)=\Omega(n^{4/3}).
```

The comparison upper bound used in [Fouz et al., §2.1, p. 886](https://link.springer.com/content/pdf/10.1007/s00453-011-9490-9.pdf#page=8) includes the baseline sorting term. The proposed substitution $`d=r`$ in the uniform-noise bound would instead give

```math
O\left(\frac n{d+1}\sqrt{n/d}+n\ln n\right)=O(n\ln n).
```

This contradicts the proposed transfer for first-pivot Quicksort. The family varies with $`n`$ as allowed by the joint parameter bound. This argument alone does not disprove a statement with $`\phi`$ fixed and constants allowed to depend on it.

## A fixed density for the related median selection claim

The same conjecture covers Hoare's Find. For this example the noise law and the density cap are fixed across all input lengths. Theorem 3.1 gives linear complexity for median selection for each fixed $`d>2`$. Use density $`1/4`$ on $`[0,2]\cup[5,7]`$ and zero elsewhere, so the proposed $`d`$ is 4. Take odd $`n`$, $`s_i=i/n`$ for $`i\le\lfloor n/4\rfloor`$ and $`s_i=1`$ thereafter. Call records with noise in $`[0,2]`$ lower records. Every lower record precedes every upper record in **value**.

For an early index $`i`$, condition on its noise falling in $`[2-n^{-1/2},2]`$, an event of probability $`1/(4\sqrt n)`$. The following estimates hold under that conditioning.

* The median is a lower record with probability at least $`1/2`$ by the binomial symmetry of the remaining labels.
* The chance that any earlier lower record exceeds the shifted value at $`i`$ is at most $`1/4`$. Only the preceding $`\lfloor\sqrt n\rfloor`$ positions can do so, each with probability at most $`1/(4\sqrt n)`$.
* There are at least $`n/10`$ later lower records above $`9/4`$ with probability $`1-e^{-\Omega(n)}`$. Each index in the final three quarters independently qualifies with probability $`(2-5/4)/4=3/16`$.
* The median exceeds $`9/4`$ with probability $`1-e^{-\Omega(n)}`$. The expected number at or below that threshold is at most $`n/8+(3n/4)(5/16)+O(1) < 0.4n`$ for large $`n`$. Apply a bounded independent sum tail bound, as for the preceding estimate.

By a union bound all four favorable events hold with probability at least $`1/4-o(1)`$. Earlier lower pivots then fall below the record at $`i`$, and earlier upper pivots exceed all lower records. Until reaching the record at $`i`$, stability forces each pivot to come from an earlier surviving position. Such a pivot cannot remove any of the designated later lower records or the target median. The median path must reach $`i`$ and retain the indicated $`n/10`$ later lower records until it does. Position $`i`$ thus contributes $`\Omega(n)`$ comparisons on an event of unconditional probability $`\Omega(n^{-1/2})`$. Summing over the early quarter gives $`\Omega(n^{3/2})`$, in contradiction with the proposed linear guarantee.

## First-middle-last median-of-three

**Additional obstruction.** With the same separated noise intervals and $`d=1/\phi=r`$, the analogous proposed $`O(n\log n)`$ sorting bound fails even when the pivot is the median of the first, middle and last current keys. The following argument only needs the median of the two endpoints and any third element. It assumes that strict sublists preserve their order.

**Caution on the source.** [Fouz et al., §5 and Corollary 5.2, pp. 899–900](https://link.springer.com/content/pdf/10.1007/s00453-011-9490-9.pdf#page=21) print a $`\Theta`$ in that corollary. The opening paragraph of §5 says the section proves lower bounds only, and Table 1 on p. 885 marks the median-of-three sorting entry $`\Omega`$. The inference from selection supplies just that lower bound. We therefore make no claim here that this particular upper bound for **uniform** noise was proved there. The obstruction below concerns a proposed upper bound for **arbitrary bounded densities**. The two earlier counterexamples do not depend on resolving the discrepancy.

Take even $`r`$, $`n=r^3`$ and the deterministic input

```math
s_i=2\min(i,n+1-i)/n,\qquad 1\le i\le n.
```

There are two arms, one increasing and one decreasing, each with the same grid of shifts. Within label $`b`$ the perturbed key is $`3b+z_i`$, with $`z_i=s_i+\xi_i`$ and $`0\le\xi_i\le1/r`$. A band consists of all keys of one label. Bands are contiguous in rank. All the following estimates hold on one event of probability tending to one.

1. Each of the $`r^2`$ bands has size between $`r/2`$ and $`2r`$, by a binomial tail bound with mean $`r`$ and a union bound.
2. Partition $`[0,1]`$ into $`J=\lfloor r/(C\log n)\rfloor`$ equal bins of width $`w=1/J`$, rounding only in the definition of $`J`$ and assigning boundary points to one bin. For every label, bin and arm there are at least one and at most $`2C\log n`$ records of that label with **deterministic** shifts in the bin. Indeed there are $`n/(2J)+O(1)`$ grid positions per arm in a bin, each with independent label probability $`1/r^2`$. The mean is $`(C/2+o(1))\log n`$. Take a large fixed $`C`$, for example 100, and use binomial bounds over at most $`2n`$ choices.

Consider any nonempty interval of ranks wholly in one band, with smallest and largest residuals $`z_0,z_1`$. If $`z_1-z_0\le 4w`$, all deterministic shifts lie in $`[z_0-1/r,z_0+4w]`$, meeting only a bounded number of bins. Hence it has $`O(\log n)`$ keys. Otherwise the bin immediately following the one containing $`z_0`$ exists, since $`z_1\le1+1/r`$ and $`1/r\le w`$. In each arm a key in that next bin has residual between $`z_0`$ and $`z_0+3w`$ and therefore belongs to the interval. Its first key in input order lies on the increasing arm and its last on the decreasing arm. By monotonicity of the **shifts** on each arm these two endpoint keys both have shifts at most $`z_0+2w`$, so residuals at most $`z_0+3w`$. At most $`O(\log n)`$ interval keys can lie below either, by the bin count applied to $`[z_0-1/r,z_0+3w]`$. This works simultaneously for all intervals, without conditioning on the path chosen by Quicksort.

In particular, in a subproblem wholly inside a band, the median of the two endpoints and any third key has rank at most $`L=O(\log n)`$ within that subproblem. The middle key can have arbitrary rank. We must also allow the algorithm to break up a band **before** it becomes a pure subproblem. The [deterministic band bound](bands.md) does that, giving at least $`m^{3/2}/(6\sqrt L)-m`$ comparisons internal to a band of size $`m`$. Sum over all $`r^2`$ bands on the event above. The resulting lower bound in probability, and hence also in expectation, is

```math
\Omega\left(\frac{r^{7/2}}{\sqrt{\log n}}\right)
=\Omega\left(\frac{n^{7/6}}{\sqrt{\log n}}\right).
```

This grows faster than $`n\log n`$. The construction is the two-arm arrangement used for an adverse pivot order, with the additional feature that the same arrangement survives in many separated bands.

## Subsequent results

The [sorting follow-up](noise-progress.md) proposes the classic bound under unimodality and gives the sharp order for unrestricted densities with the [matching median-of-three construction](noise-median-lower.md). The [selection follow-up](noise-find.md) treats the worst rank and explains how the median question differs even for connected supports. See the [audit](../audit/adaptive.md) for the source check and finite tests.
