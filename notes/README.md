# Research index

[Manuscripts](../papers/README.md) · [Open questions](../README.md#major-conjectures-and-explicit-open-questions) · [Literature record](../literature/README.md) · [Audit reports](../audit/README.md) · [Reproduction guide](../REPRODUCE.md)

**8 December 2026.** This index separates results in the cited literature from the proposed arguments in this repository. All repository proofs await independent review. The [second audit](../audit/README.md) covered twelve original notes and the band lemma. Its reports refer to the versions reviewed then.

The eight later notes cover [left derivatives](left-derivatives.md), [sign changes](sign-changes.md), [rare tails](rare-tails.md), [symbol costs](symbol-progress.md), [pivot rules](pivot-progress.md), [noise and sorting](noise-progress.md), [the median-of-three lower bound](noise-median-lower.md) and [selection](noise-find.md).

## Classical comparison law

Take distinct keys and independent uniform pivots. Let $`Y_n=(C_n-\mathbb E C_n)/n`$, where $`C_n`$ counts key comparisons. Write $`Z`$ for its limit in law, $`F`$ for the limiting distribution function and $`f`$ for the density. All logarithms are natural.

### Distributional rates and finite arrays

[Fill and Janson, revised p. 3](https://www.ams.jhu.edu/~fill/papers/quick_asy.pdf#page=4) conjecture the order of approximation in Kolmogorov and minimal $`L^p`$ distance. The [local limit theorem](https://arxiv.org/pdf/1701.04365#page=2) is already in the literature. Our [rates draft](rates.md#question-and-proposed-answer) proposes a first correction and leading constants at scale $`(\log n)/n`$ for every fixed finite $`p\ge1`$. Its transport argument optimizes over couplings. The binary search tree martingale uses one specific coupling.

| Approximation | Scope and dependencies |
|---|---|
| [Distribution functions and lattice masses](rates.md#4-inversion) | The proposed first corrections are $`-f'(x)(\log n)/n`$ and $`-f''(x)(\log n)/n`$ respectively, with the lattice probability multiplied by $`n`$. The [transport audit](../audit/transport.md) explains the additional smoothing needed for the Wasserstein constant. |
| [Polynomial probability levels](deviations.md) | For either limiting tail $`T(x)\ge n^{-A}`$ with fixed $`A>0`$, the proposed relative errors for tails and individual lattice masses are $`O_{A,\epsilon}(n^{-1/2+\epsilon})`$ using published transport bounds. The rates draft improves the exponent to $`-1+\epsilon`$. |
| [Rarer tail probabilities](rare-tails.md#proposed-bounds) | A stopped martingale gives a ratio tending to one down to $`T(x)\ge e^{-A}`$ for $`\log n\le A=o(n^{1/7}(\log n)^{2/7})`$. This uses published estimates. With the derivative drafts the sufficient ranges extend to $`A=o(n^{1/5}(\log n)^{2/5})`$ on the left and $`A=o(n^{1/3})`$ on the right. No individual mass estimate follows in these longer ranges. |

Compare [Fill and Hung, Theorems 3.3–3.4](https://arxiv.org/pdf/1903.07775#page=12). The [finite-law calculation](../results/transport.txt) and [extrapolation checks](../results/variant-checks.txt) test parts of the arguments at finite sizes.

### Tails and shape

[How the two sides of the density compare](asymmetry.md) builds on Paper 4. At every pair of points of equal height, the left slope is steeper in absolute value. A [companion graph](../output/figures/quicksort-asymmetry.png) shows why the tail probabilities switch order at a smaller distance from the mean than the densities do. The note also gives a conjecture on the third derivative of the log density.

The [expanded shape manuscript](../output/pdf/quicksort-shape.pdf) and [audit](../audit/shape.md) supersede the earlier numerical evidence on the mode and order eight. They also give strict log-concavity and identify a nonconstant left-tail correction. The following entries describe the earlier notes.

* [Fill and Hung, p. 5](https://arxiv.org/pdf/1903.07775#page=5) ask to remove a double-logarithmic loss. The [balanced-split argument](limit-law.md#1-the-left-tail-at-bounded-logarithmic-error) gives bounded error for the density and derivative suprema. The [stopped-tree argument](left-derivatives.md#3-a-uniform-local-estimate-on-good-trees) uses the elementary density lower bound to obtain eventual pointwise positivity for every fixed derivative.
* The sharper claim $`f^{(k)}(-x)\sim I'(x)^k f(-x)`$ uses the [rate function with a periodic correction](left-refinement.md) and [concentration of tilted slopes](left-derivatives.md#4-differentiability-of-the-rate-and-concentration-of-the-slopes). It leaves the constant and prefactor questions from [Knessl and Szpankowski](https://dmtcs.episciences.org/en/articles/252) open.
* The [right-tail draft](right-tail.md) treats the density, survival function, moment generating function and derivatives using the [corrected predictions](https://arxiv.org/pdf/1903.07775#page=4). They share one unspecified positive multiplier. The [kernel audit](../audit/right-tail.md) distinguishes the analytic estimates from a finite cancellation test.

[Fill's BIRS questions](https://archive.birs.ca/files/2016/16w5048/files/Fill.pdf#page=46) also concern shape and divisibility. Three conclusions require different evidence.

| Claim | Evidence and limits |
|---|---|
| Infinite divisibility fails | The [negative twelfth cumulant](limit-law.md#2-infinite-divisibility) is already visible in [Hennequin's table](https://www.numdam.org/item/ITA_1989__23_3_317_0.pdf#page=17). A separate [square test](../audit/limit-law.md) excludes every nontrivial i.i.d. root in the draft. |
| The excess of sign changes diverges | The [transform argument](sign-changes.md#3-why-the-excess-cannot-remain-bounded) uses the published left-tail upper bound and positive density. The [order-eleven certificate](../results/signs.txt) instead uses moments through order 90. Neither lower bound needs the tail drafts. |
| Each fixed derivative has finitely many real zeros | This deduction uses **both** proposed eventual sign results and [analyticity](https://arxiv.org/pdf/1605.04018#page=2). The [sampled changes at order eight](sign-changes.md#4-numerical-candidate-for-the-first-exception) and [mode estimate](limit-law.md#4-a-numerical-test-of-the-two-remaining-shape-questions) are numerical evidence only. |

[An independent transform calculation](picard-seed.md) uses Picard iteration and a certified polynomial residual near zero. It also gives a sufficient continuation test. The original Paper 4 grid verifier remains in use.

## Split-tree path lengths

Ordinary Quicksort is the uniform binary member of this family. These notes distinguish what survives a change of split law from what fails, with [literature and scope](../literature/README.md#split-tree-path-length-limits).

* [Density and shape](split-shape.md) gives an analytic density argument for every nondegenerate split-tree limit, examples with arbitrarily many modes and a negative-skewness example.
* [Counting peaks and testing log-concavity](peak-criteria.md) gives necessary and sufficient criteria in terms of moments computed from the split law.
* [Geometric strings of unary steps](geometric-peaks.md) yield a family with one peak near one end of its parameter range and infinitely many peaks near the other. The density is never log-concave.
* [Ranking finite trees](entropy-ranks.md) reduces log-concavity to the rank of one tree after a small increase in its leaf entropy. A grid of these tests converges to the first failure parameter.
* [Deleting a competitor](rank-deletion.md) gives nested tests. The [rank bounds](rank-window.md) cover every rank for 961 through one billion trees from parameter 12 through the local threshold. [Conditioning on the roots](rank-conditioning.md) gives gaps of both signs at the threshold.
* [Parameter dependence](parameter-count.md) proves there are only finitely many changes of log-concavity on each compact positive parameter interval. The [local branch analysis](transition-branches.md) gives rational opening orders and the asymptotic rank size needed to detect failure. [Smoothness at zero](smooth-zero.md) forces any accumulating transitions to have maximum curvature vanishing faster than every power.
* [The first singularity of the total rank decrease](transition-singularities.md) characterizes the first loss of log-concavity in either direction from parameter 1. The known threshold gives a singularity even if an earlier failure exists. At its contact the [root and descendant splits](root-response.md) move curvature in opposite directions.
* [The response of the full split tree](split-response.md) separates the variance contribution and bounds the remaining sum over generations. A [return to log-concavity](return-pointwise.md) would require the residual to dominate at all last contacts throughout an interval ending at the return. [Large parameters](large-residual.md) give local contacts with arbitrarily large opposing ratios. The [response by subtree mass](mass-response.md) has a definite sign at all sufficiently small masses at a quadratic contact.
* [Differentiating on the same split tree](return-transport.md) removes the change of variance and gives finite-depth error bounds. [Two tests for a return](return-chords.md) use three points of a Gaussian-smoothed density or two equal scores of the original density. At the [largest increase of the score](return-chords.md#the-largest-increase-of-the-unsmoothed-score), the variance term always favors persistence of a failure. [Comparing the beta splits directly](beta-split-order.md) gives a coupling at each node and a certified obstruction to an independent convolution factor between parameter 12 and the critical law.
* At a proposed return, the [normalized response has a simple pole](score-gap-residues.md). The [generation expansion](integrating-split-response.md) controls the integrable remainder. With [different root and descendant parameters](subcritical-two-level.md), there are paths with infinitely many returns even as both parameters increase below the homogeneous threshold and the variance decreases.
* [Conditional scores at a contact](split-contact.md) give necessary integral inequalities in the split coordinate. A [convolution inequality](tilt-convolution.md) bounds the variance of every left tilt for beta parameters at least 1.
* [Curvature from moments](curvature-moments.md) recovers the infimum of the negative log curvature from a sequence of finite matrix pairs.
* [A Gaussian test](gaussian-criterion.md) replaces a search over polynomial degrees with two scalar equations for a fixed law. There are also stationary point tests for a whole parameter interval. [Exponential tilting](gaussian-tilts.md) puts the Gaussian variance in the unit interval. The [split mixture example](gaussian-split-obstruction.md) shows why log-concave children and any finite list of fixed-point moments do not suffice.
* [The limit at parameter zero](beta-zero.md) identifies the rescaled distribution with a compensated entropy martingale in critical beta-splitting. An [endpoint inversion](beta-zero-window.md) certifies strict negative curvature on $`[-13/4,5]`$, with over 99.945% of the mass there. A [one-sided score comparison](gaussian-endpoint.md#a-right-hand-score-comparison-without-a-global-shape-assumption) and the split equation localize every possible return contact near parameter zero below rank $`5.493\cdot10^{-13}`$.
* The [right-tail theorem](beta-right-curvature.md) and the [left-tail argument at zero](beta-left-zero.md) give common tail cutoffs for bounded parameter ranges in the entropy scaling. This proves global strict log-concavity on an open interval around parameter 1.
* [The symmetric beta threshold](beta-transition.md) lies between 12.0094953987257 and 12.0094953987259. It is the largest globally log-concave parameter. Excluding an earlier loss and return remains open. A [wider check](beta-window.md) certifies log-concavity on an interval containing all but less than $`8\times10^{-14}`$ of the mass for every parameter from 12 through the threshold. The [Gaussian window](gaussian-window.md) excludes contacts at every positive smoothing variance on $`[-5.2,31]`$ in the same scale.
* [Global log-concavity at the threshold](critical-saddle.md) follows by combining signed Fourier inversion on $`[1449,2100000]`$ with the [central window](critical-window.md), [left half-line](critical-left-inversion.md), [finite right panels](critical-right-finite.md) and [far-right inversion](early-right.md). There is exactly one point of zero log curvature.
* The [global median-of-three proof](../research/limiting-densities/median-of-three/beta2-global-proof.pdf) establishes strictly negative log curvature on the real line for the Beta(2,2) split. The [earlier compact calculation](beta2.md) isolates its unique mode. The [stability theorem](beta-right-curvature.md) extends the strict sign to an open parameter interval around 2.
* [Between ordinary and median-of-three Quicksort](beta-one-to-two.md), every polynomial score test through degree 12 has a uniform positive margin on the entire symmetric parameter interval from 1 to 2. The [pointwise certificate](beta-interior-window.md) gives a unique global maximum and a strictly negative log-curvature bound throughout a common interval of mass above 97.45%. Global log-concavity across that parameter interval is open.
* [Concentrated beta splits](beta-shape.md) gives the large-parameter limit and first counterexample. The [polynomial test](beta-matrix.md), [continuum certificate](beta-continuum.md) and [large-parameter argument](beta-range.md) together exclude log-concavity for all real parameters at least 12.75 without Fourier inversion.
* [Asymmetric beta splits](asymmetric-beta.md) have a smooth local boundary of global log-concavity at three parameter pairs. The peak count stays at one on both sides. The [large-concentration estimates](asymmetric-beta-concentration.md) give an explicit region of failure and identify a position with positive log curvature in a wider asymptotic range.
* [Entropy and tails](split-tails.md) gives the two double-logarithmic rates. The [left-tail analysis](beta-left-curvature.md) proves eventual strict log-concavity and multiplicative asymptotics for every positive Dirichlet parameter vector.

## Symbol comparisons

Keys are i.i.d. infinite words over a finite ordered alphabet, and the earliest key in each subproblem is the pivot. Let $`S_n`$ count symbol comparisons, $`S(t)=S_{N(t)}`$ use an independent rate-one Poisson clock, and $`Y`$ denote the centered symbol limit on the same input stream. Write $`q_k`$ for the probability that two keys share their first $`k`$ symbols.

[Fill, Remark 3.2(f)](https://arxiv.org/pdf/1202.2601#page=11) asks about almost-sure convergence. The [power condition](symbols.md#1-almost-sure-convergence-under-a-power-summability-condition) and [endpoint counterexample](endpoint.md) were reviewed [together](../audit/symbols.md). The [later test](symbol-progress.md#1-an-iterated-logarithm-test) proposes sufficiency in both models when

```math
\sum_{k\ge0}\sqrt{q_k}\,L(q_k)<\infty,
\qquad L(q)=\sqrt{\log(e+\log(1/q))}.
```

For each finite nonnegative $`W(q)=o(L(q))`$ as $`q\downarrow0`$, the draft constructs a continuous nonstationary source for which the sum with weight $`1+W`$ converges but the centered normalized costs have infinite limsup almost surely. The example can depend on $`W`$.

For fair bits, [Bindjeme and Fill](https://arxiv.org/pdf/1201.6444) established nondegeneracy. The [covariance calculation](symbols.md#2-a-covariance-formula-and-the-fair-bit-variance) gives $`2.191382478966\le\mathrm{Var}(Y)\le2.191382485028`$ conditional on the series derivation. The following **residuals** have their own proposed Gaussian limits after division by their asymptotic standard deviations.

| Residual | Proposed variance equivalent |
|---|---|
| [Fixed size](symbol-progress.md#2-the-fixed-size-fair-bit-residual) $`S_n-\mathbb E S_n-nY`$ | $`2n(\log n)^3/(3(\log 2)^2)`$ |
| [Poisson time](symbol-progress.md#3-a-poisson-clock-changes-the-leading-scale) $`S(t)-\mathbb E S(t)-tY`$ | $`t(\log t)^4/(\log 2)^2`$ |

The [finite record checks](../results/symbol-residual.txt) address the tree identities. The Poisson variance includes fluctuation of the sample size itself.

## Pivots and implementation choices

### Limited independence

[Knudsen and Stöckel, Table 2](https://arxiv.org/pdf/1502.05729#page=6) treat global schedules and [§6](https://arxiv.org/pdf/1502.05729#page=12) distinguishes selecting positions in changing lists. The following claims concern expected key comparisons.

| Model | Proposed conclusion |
|---|---|
| [Precomputed key indices with replacement or continuous key priorities](limited-independence.md#status-by-model) | Worst-case cost is $`\Theta(n\log^2 n)`$ under pairwise independence and $`\Theta(n\log n)`$ under three-wise independence. See the [audit](../audit/limited-independence.md) for repeats and cleanup. |
| [Stable left-first depth-first traversal](pivot-progress.md#1-no-fixed-independence-level-suffices-for-one-depth-first-convention) | Each nonempty call consumes a draw, including singletons. Some $`k`$-wise law costs $`\Omega_k(n^{1+1/(2k+4)})`$ even on sorted input, for every fixed $`k`$. For $`k\ge C\log n`$ with sufficiently large $`C`$, $`k`$-wise independence suffices for $`O(n\log n)`$. |
| [Stable largest-first traversal](pivot-progress.md#a-different-threshold-when-always-processing-the-largest-list) | On sorted or reverse-sorted input, pairwise independence suffices for $`O(n\log n)`$ and one-wise uniformity fails. The same upper bound for arbitrary input is unresolved. |

### Several pivots

[Holmgren et al., v2, Remark 5](https://arxiv.org/pdf/2503.22334v2#page=4) ask about uniqueness among centered integrable fixed points. The [direct truncation argument](variants.md#centered-integrable-fixed-points) gives uniqueness. The conclusion also follows from general smoothing-transform theory.

For their [conjectures after (2)](https://arxiv.org/pdf/2503.22334v2#page=3), the [original argument](variants.md) and [audit](../audit/variants.md) show that at least one of four implementations fails. The [coefficient calculation](pivot-progress.md#2-selection-sort-fails-all-three-64-pivot-extensions) specifies straight selection sort for the pivots and all terminal lists. At 64 pivots it yields simultaneous failure of the finer mean expansion and the Kolmogorov and minimal $`L^p`$ rates along one subsequence. This leaves [Theorem 7 for two through four pivots](https://arxiv.org/pdf/2503.22334v2#page=5) intact. See the [spectral disk](../results/multipivot.txt) and [coefficient checks](../results/pivot-progress.txt).

### Equal keys and adaptive stopping

* [Wild, §12](https://www.wild-inter.net/publications/wild-2018.pdf#page=29) asks about arbitrary multiset profiles. The [direct entropy argument](equal-keys.md) proposes an additive $`O_k(n)`$ error for fixed odd sample size $`k`$ under stable three-way partitioning. It gives a truncated entropy for rare i.i.d. keys and a restricted multiway extension. A ratio conclusion requires growing entropy. The [input-model counterexample](../audit/equal-keys.md) concerns a separate comparison at $`k=1`$.
* [Sen, §5.1](https://arxiv.org/pdf/2506.08261v3) asks about confidence, singleton runs, workspace and shuffled subsequences. The [adaptive note](adaptive.md) gives a two-run example requiring the extra $`n\log n/\log\log n`$ scale for polynomial confidence. The singleton result changes the stopping test. The constant-workspace construction uses the stated word-RAM assumptions.
* [SkeletonSort](https://arxiv.org/pdf/2610.15828v1) already gives the expected entropy bound for shuffled monotone subsequences of distinct keys. The [additional claim](adaptive.md#proposed-strengthening-for-skeletonsort) concerns high probability for that algorithm. It does not establish the same bound for Sen's original stopping rule.

## Additive noise and selection

[Fouz et al., conclusion](https://arxiv.org/pdf/0904.3898#page=21) ask whether uniform noise of width $`d`$ can be replaced by any common density bounded by $`\phi=1/d`$. The notes assume independent noise, shifts in $`[0,1]`$ and stable partitioning. Counts below charge partition comparisons.

| Task | Proposed conclusion |
|---|---|
| First-pivot and first-middle-last median-of-three sorting | The [original counterexamples](smoothed.md) use separated bands. The [band lemma](bands.md) allows arbitrary mixed-band pivots. The [sharp upper and first-pivot lower bounds](noise-progress.md) and [matching median-of-three example](noise-median-lower.md) give worst expected cost $`\Theta(n\log n+\min\{n^2,n\sqrt{n\phi}\})`$. Unimodality restores the uniform-width upper bound. |
| Selecting the worst rank | For **every** stable rule choosing between the current endpoint values, the [upper bound](noise-find.md#1-general-result) places the maximum over ranks inside the expectation. The [matching lower bound](noise-find.md#9-a-fixed-target-already-attains-the-worst-order) needs only fixed rank $`n`$ and uniform noise. The common order is $`n+n\min(1,\phi)\min(n,\sqrt{n\phi})`$. |
| Selecting the median | The [fixed-density counterexample](smoothed.md#a-fixed-density-for-the-related-median-selection-claim) defeats a linear bound for unrestricted densities. The [log-concave case](noise-find.md) gives sharp orders on both sides of $`d=2`$, including $`\Theta(n\log n)`$ at equality. |

The [earlier audit](../audit/adaptive.md) identifies a discrepancy between a printed order and the direction proved for uniform noise. The [endpoint comparison](noise-progress.md#4-endpoint-domination-for-sorting-and-selection) supplies a separate upper-bound argument. The [exhaustive check](../results/noise-domination.txt) also records a seven-key counterexample to switching sides in a greedy lower bound.
