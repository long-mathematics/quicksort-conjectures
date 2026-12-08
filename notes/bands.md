# How much can pivots outside a noise band save?

**Auxiliary lemma, 8 December 2026.** The [smoothed analysis note](smoothed.md) constructs inputs on which a pivot chosen from a subproblem inside a single band is near its lower end in rank. A possible objection is that the sort could split most bands efficiently before they are isolated. This lemma allows arbitrary pivot choices in every mixed subproblem.

## Statement

Consider a Quicksort tree on distinct records, using the [comparison convention of Fouz et al., §1.1](https://arxiv.org/pdf/0904.3898#page=3). Fix any interval of $`m`$ consecutive ranks, called a band. Suppose that in every node containing only keys from this band the pivot's rank within the node is at most the positive integer $`L`$. Count comparisons between two keys from the band. Then there are at least

```math
\frac{m^{3/2}}{6\sqrt L}-m
```

such comparisons. The estimate holds deterministically, even with arbitrary pivot choices that depend on the entire input at mixed nodes. It can be summed over disjoint bands because the counted pairs are disjoint.

## Proof by the number of exposed sides

Keep only pivots in the band, including singletons. At a subproblem having $`s`$ band keys, an outside pivot sends all $`s`$ to one child. Contract that step. At the first pivot inside the band charge $`s`$, which equals its internal comparison count plus one. The total charge is therefore the desired count plus $`m`$.

An outside key can be smaller than the whole band or larger than the whole band. Say that the node has at most $`i`$ exposed sides if at most $`i`$ of these two classes are present. Along a contracted step sides can disappear but never reappear. The estimates below hold for every tree in each class, including the empty tree.

**Zero sides.** The charge is at least $`s^2/(2L)`$. If the pivot rank is $`k\le L`$, the larger-key child alone has $`s-k`$ keys. Induction works because $`s^2-(s-k)^2\le2Ls`$.

**At most one side.** The charge is at least $`s^{3/2}/(3\sqrt L)`$. After the split at least one child is pure. If it has $`j`$ keys, the other has $`s-1-j`$ band keys and at most one exposed side. By induction it suffices that

```math
\frac{s^{3/2}-(s-1-j)^{3/2}}{3\sqrt L}
\le \frac{1+j}{2}\sqrt{\frac{s}{L}}
\le s+\frac{j^2}{2L}.
```

The first step uses the derivative at $`s`$. For the second, use $`\sqrt{s/L}\le s`$ for $`s\ge1`$ and $`j\sqrt{s/L}\le s/2+j^2/(2L)`$. When the exterior is absent either child can be designated pure.

**At most two sides.** Each child now has at most one exposed side, since a pivot in the band separates all lower exterior keys from all upper exterior keys. Convexity gives a charge of at least

```math
s+\frac{j^{3/2}+(s-1-j)^{3/2}}{3\sqrt L}
\ge s+\frac{(s-1)^{3/2}}{3\sqrt{2L}}
\ge \frac{s^{3/2}}{6\sqrt L}.
```

The last inequality uses $`s^{3/2}-(s-1)^{3/2}\le3\sqrt s/2`$. Apply this at the root and subtract the $`m`$ pivot units.

For $`n=r^3`$ keys in $`r^2`$ disjoint rank bands covering all keys and sharing $`L=O(\log n)`$, summing and using convexity yields at least

```math
\frac{r^2}{6\sqrt L}\left(\frac n{r^2}\right)^{3/2}-n
=\Omega\left(\frac{n^{7/6}}{\sqrt{\log n}}\right).
```

No lower bound on individual occupancies is needed. The [exact dynamic program](../scripts/check_bands.py) minimizes the relaxed charge over all splits for ten choices of $`L`$ through size 512. It allows the maximum number of exterior sides to persist even when a real input would lose them. The [saved minima](../results/bands.txt) check the inequalities for those finite sizes. The induction gives the general bound.
