# Adversarial review of the limited-independence threshold

**Reviewed 7 December 2026.** I checked the [proof draft](../notes/limited-independence.md) against [Knudsen and Stöckel, Table 2 and §6](https://arxiv.org/pdf/1502.05729#page=11). I found no counterexample or outstanding proof gap in the proposed three-wise upper bound or the pairwise lower bound **for precomputed schedules and ordinary key comparisons**. This is an internal audit. It does not establish novelty, a sharp running-time bound under arbitrary implementations, or a threshold for random positions in the current subarray.

**Later results.** A [separate analysis of adaptive positions](../notes/pivot-progress.md#1-no-fixed-independence-level-suffices-for-one-depth-first-convention) distinguishes depth-first traversal with singleton draws from processing the largest list first.

## Attempts to break the argument

| Objection | Resolution |
|---|---|
| A key index could mean a position in a mutable array. | §6 specifies the original key $`x_{Y_i}`$, while Setting 2 orders fixed keys by their priorities. A fixed relabeling to sorted ranks preserves the relevant joint laws. A mutable position model would require another proof. |
| A repeated key might create another comparison or a missed separation. | Keep the first hit and append the missed keys in cleanup order. The first pivot on an inclusive rank interval decides the fate of its endpoints. Even if a singleton has already been retired, assigning it its scheduled zero-cost turn cannot change a comparison. The full list of draws, including repetitions, is used only to upper-bound occupancy. |
| A chain might restart after an unrelated pivot, or an early draw from the intervening block might itself be skipped. | The unresolved interval containing a target is nested until the target is removed. A comparison from the right permanently removes that pivot and all greater candidates from future consideration for this target. If any intervening rank was drawn, its first hit or a still earlier split already forbids the later endpoint comparison. This holds on both sides. |
| Conditioning on an empty intervening block can completely destroy three-wise independence. | The proof only uses $`C\le 4s\mathbf 1_E+T`$ for the window's comparison count. The unconditional triple count $`T`$ is computed on all points, including off $`E`$. Distinct coordinates mean distinct original keys for priorities and distinct times for draws, even if the drawn keys agree. |
| Truncation or rounding might give more than $`O(L^3/s^4)`$ expected triples. | Use the full dyadic rectangle and leave missing rows or columns empty. In Setting 1, $`1\le L=tm/n\le\min(t,m)`$, and the latter is integral, so $`s=\lceil L^{4/5}\rceil`$ fits both dimensions. Hence $`\lceil t/s\rceil\le 2t/s`$ and likewise for $`m`$. In Setting 2, $`s\le m`$ suffices. The two costs are $`O(L^{-1/5})`$ each, summable over doubling windows. |
| A bad cleanup order could undo the bound. | Even an adversarial ordering of all remaining keys costs at most $`m`$ comparisons to the fixed target in the block, and only if the intervening block was missed for all $`n`$ draws. This event has probability at most $`1/(m-1)`$ for $`m\ge2`$ by the variance bound. Arbitrarily repeating comparisons during cleanup is outside ordinary Quicksort. |
| The min-wise example could bias only a single interval, or a nonzero affine slope could violate pairwise independence. | Translation preserves the independent uniform shift in the continuous and grid rectangles. Linearity of expectation needs no independence among interval witnesses. In Setting 1 the draw law includes the zero slope. Only the lower-bound event restricts to nonzero slopes. The inverse affine map is uniform over invertible affine maps given this restriction. |
| A prime-size construction could fail at other input sizes or arrive too late. | Independent Bernoulli labels select block positions. Conditional on all labels, every pair is uniform and independent within the designated blocks, including the transition to fresh draws. Averaging gives the required pair law. The rectangle with $`q\ge2`$ gives a first-hit time below $`P/4`$, so $`P/2`$ block draws suffice. The sum through $`m\le\sqrt P/4`$ still has order $`\log^2 P`$. |

The revised note makes the first-hit rule explicit and independently rederives the pairwise upper bound by Cauchy–Schwarz. The lower construction uses [Broder et al., Theorem 11](https://www.cse.iitb.ac.in/~soumen/readings/papers/BroderCFM2000minwise.pdf#page=20) as motivation. The discrete grid proof directly counts rectangles, so it does not extend that theorem's stated small-interval asymptotic outside its range.

## Finite attempts to falsify the model

Run [the standard-library Python test](../code/limited_independence_check.py) from the repository root with assertions enabled. [Saved output](../results/limited-independence.txt).

```sh
python3 code/limited_independence_check.py
```

- All 6,635 schedules through $`n=5`$, counting each possible ordering of the unhit keys separately, passed. Explicit interval splitting agreed with the minimum first-hit characterization on every rank pair, including orientation and time. This includes every tie-free priority permutation at these sizes.
- All 1,331 degree-at-most-two polynomials over the field of 11 elements were tested with increasing and decreasing cleanup orders. The test verifies the full joint law on every triple of time indices by enumeration. The family has many repeated draws, including constant schedules.
- All 260,112 slope/start witnesses in the specified reduced-fraction boxes at prime 1031 and $`2\le m\le8`$ passed the early-arrival, disjointness and minimum tests, using integer inequalities.

These checks test the combinatorial mechanics. They cannot establish a uniform asymptotic estimate.

## Literature check

Searches combined *Quicksort*, *limited independence*, *3-independent*, *3-wise*, *pairwise*, *min-wise*, *treaps*, the 2015 paper's title, and the authors' names. [Kesselheim and Mehlhorn's 2016 Lecture 13, §7.1](https://www.mpi-inf.mpg.de/fileadmin/inf/d1/teaching/summer16/random/LimitedRandomness.pdf#page=7) explicitly poses both threshold questions. [Lin, Luo and Woodruff (2022), Theorem 3.15](https://proceedings.mlr.press/v162/lin22f/lin22f.pdf) uses a related four-wise analysis in a learned treap setting. I did not locate a later proof or contrary result for these two precomputed Quicksort schedules. This negative search finding is provisional.
