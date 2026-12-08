# Bounded density does not control the shape of additive noise

**Research draft, 7 December 2026.** Two proposed counterexamples to the unrestricted density conjecture, for review.

## Source and scope

[Fouz, Kufleitner, Manthey and Zeini Jahromi, Algorithmica 62 (2012), §§1.1–1.2, 3 and 7](https://link.springer.com/content/pdf/10.1007/s00453-011-9490-9.pdf) ([preprint](https://arxiv.org/pdf/0904.3898)) consider deterministic inputs $`s_i\in[0,1]`$ with independent additive noise. The classic algorithm takes the first pivot and preserves the order in each strict sublist. The final conjecture asks whether all upper bounds for uniform noise on $`[0,d]`$ transfer to an arbitrary common noise density bounded by $`\phi`$, on setting $`d=1/\phi`$. The published conclusion explicitly allows growing $`d`$. For the underlying uniform-noise Quicksort theorem see [Damerow et al., ACM Transactions on Algorithms 8 (2012)](https://doi.org/10.1145/2229163.2229174).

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

The proposed substitution $`d=r`$ in the uniform-noise bound would instead give

```math
O\left(\frac n{d+1}\sqrt{n/d}+n\ln n\right)=O(n\ln n).
```

This contradicts the proposed transfer for first-pivot Quicksort. The family varies with $`n`$ as allowed by the joint parameter bound. This argument alone does not disprove a statement with $`\phi`$ fixed and constants allowed to depend on it.

## A fixed density for the related median selection claim

The same conjecture covers Hoare's Find. Theorem 3.1 gives linear complexity for median selection for each fixed $`d>2`$. Use density $`1/4`$ on $`[0,2]\cup[5,7]`$ and zero elsewhere, so the proposed $`d`$ is 4. Take odd $`n`$, $`s_i=i/n`$ for $`i\le\lfloor n/4\rfloor`$ and $`s_i=1`$ thereafter. Call records with noise in $`[0,2]`$ lower records. Every lower record precedes every upper record in **value**.

For an early index $`i`$, condition on its noise falling in $`[2-n^{-1/2},2]`$, an event of probability $`1/(4\sqrt n)`$. The following estimates hold under that conditioning.

* The median is a lower record with probability at least $`1/2`$ by the binomial symmetry of the remaining labels.
* The chance that any earlier lower record exceeds the shifted value at $`i`$ is at most $`1/4`$. Only the preceding $`\lfloor\sqrt n\rfloor`$ positions can do so, each with probability at most $`1/(4\sqrt n)`$.
* There are at least $`n/10`$ later lower records above $`9/4`$ with probability $`1-e^{-\Omega(n)}`$. Each index in the final three quarters independently qualifies with probability $`(2-5/4)/4=3/16`$.
* The median exceeds $`9/4`$ with probability $`1-e^{-\Omega(n)}`$. The expected number at or below that threshold is at most $`n/8+(3n/4)(5/16)+O(1)<0.4n`$ for large $`n`$. Apply a bounded independent sum tail bound, as for the preceding estimate.

By a union bound all four favorable events hold with probability at least $`1/4-o(1)`$. Earlier lower pivots then fall below the record at $`i`$, and earlier upper pivots exceed all lower records. The median path must reach $`i`$ and retain the indicated $`n/10`$ later lower records until it does. Position $`i`$ thus contributes $`\Omega(n)`$ comparisons on an event of unconditional probability $`\Omega(n^{-1/2})`$. Summing over the early quarter gives $`\Omega(n^{3/2})`$, in contradiction with the proposed linear guarantee.

These examples leave the uniform-interval theorems intact. A natural further question is which additional shape assumptions on the density suffice for the same Quicksort bound, for example log-concavity. Neither construction analyzes the first-middle-last median-of-three pivot rule.
