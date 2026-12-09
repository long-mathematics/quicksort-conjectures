# Quicksort conjectures

[Manuscripts and Hexagon source packages](papers/README.md) · [Research index](notes/README.md) · [Literature search](literature/README.md) · [Proof audits](audit/README.md) · [Reproduce the checks](REPRODUCE.md)

We study how Quicksort behaves, from the distribution of comparison counts to the effects of pivot choice. The [research index](notes/README.md) connects the questions to proofs and computational evidence.

## The limiting Quicksort density

How much does the comparison count vary from run to run? The curve shows the limiting distribution for random-pivot Quicksort on distinct keys. Zero marks the average. On a million keys, +1 means a million more comparisons than expected.

![The Quicksort density peaks at −0.27164, left of the mean at zero. The shaded tails contain about 2.6% of the probability below −1 and 7.6% above +1.](output/figures/quicksort-density.png)

**The right tail is longer.** In the limit, using at least one extra comparison per key is nearly three times as likely as saving that much (7.6% versus 2.6%). [Paper 4](output/pdf/quicksort-shape.pdf) gives a computer-assisted proof that the density has a single peak and is strictly log-concave.

[Vector graph (SVG)](output/figures/quicksort-density.svg) · [Reproduce the graph](REPRODUCE.md#readme-figure)

## Hexagon submissions

**Research status · 9 December 2026.** The proofs and counterexamples proposed here are AI-assisted drafts awaiting independent mathematical review. We mark a question open when neither our search nor our drafts supply a resolution. We make no priority claim.

| Manuscript (PDF) | Hexagon ID | Received (UTC) | Status on 8 Dec 2026 |
|---|---|---|---|
| [Sharp Left-Tail Bounds for the Limiting Quicksort Distribution](output/pdf/quicksort-left-tail.pdf) | [2612.00776v1](https://hexagonmath.org/2612.00776v1) | 8 Dec 2026, 06:34 | Published 8 Dec 2026 |
| [Convolution Roots and Excess Sign Changes of the Quicksort Density](output/pdf/quicksort-sign-changes.pdf) | [2612.00777v1](https://hexagonmath.org/2612.00777v1) | 8 Dec 2026, 06:39 | Published 8 Dec 2026 |
| [Sharp Kolmogorov and Wasserstein Rates for Quicksort](output/pdf/quicksort-convergence-rates.pdf) | [2612.00784v1](https://hexagonmath.org/2612.00784v1) | 8 Dec 2026, 07:11 | Published 8 Dec 2026 |
| [Strict Log-Concavity, Derivative Zeros, and Periodic Tail Asymptotics of the Limiting Quicksort Density](output/pdf/quicksort-shape.pdf) | `2612.00792v1` | 8 Dec 2026, 09:27 | Under review |

<!-- After each confirmed Hexagon submission, update this table and papers/README.md from the receipt. Link the identifier to the public record once available. Keep private receipt URLs out of the repository. -->

All four papers compiled successfully. They list Christopher D. Long as sole contributor, use [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), and are filed under math.PR (Probability) with a cross-list in cs.DS (Data Structures and Algorithms). [Submission details and source archives](papers/README.md#hexagon-submissions) · [Audit of Papers 1 and 2](audit/manuscripts.md) · [Audit of Paper 3](audit/convergence-rates.md) · [Audit of Paper 4](audit/shape.md) · [Exact arithmetic checks](results/paper2.txt)

- **Left-tail bounds.** The paper answers Fill and Hung’s bounded-error question and proves their consecutive-order limit. The later [shape paper](output/pdf/quicksort-shape.pdf#page=16) gives the prefactors and detects a nonconstant oscillation.
- **Convolution roots and sign changes.** The paper excludes all integer convolution roots of order at least two, certifies at least thirteen sign changes at order eleven, and characterizes bounded excess under explicit hypotheses.
- **Convergence rates.** The paper addresses both Fill–Janson rate conjectures, identifies the leading constants for Kolmogorov distance and every fixed finite Wasserstein order, and gives uniform corrections for the distribution function and lattice probabilities.
- **Shape and tails.** Paper 4 gives a computer-assisted proof of strict log-concavity, identifies order eight as the first excess of derivative zeros and gives a nonconstant left-tail correction. [Reproduce the checks](papers/shape/REPRODUCE.txt) · [Verification results](papers/shape/CHECKS.txt)

## Major conjectures and explicit open questions

For ordinary Quicksort on distinct keys, let $`C_n`$ count key comparisons with a fresh uniform pivot at each step. Write $`Z`$ for the limit in law of $`(C_n-\mathbb E C_n)/n`$, with density $`f`$ and distribution function $`F`$.

| Open question | What the current work gives |
|---|---|
| [Is the density unimodal? Is it log-concave?](https://archive.birs.ca/files/2016/16w5048/files/Fill.pdf#page=46) | A [computer-assisted proof draft](output/pdf/quicksort-shape.pdf) gives strictly negative log-density curvature everywhere and encloses the mode near −0.271635557400514. [Audit](audit/shape.md) · [Source](papers/shape/main.tex) · [Reproduce the finite checks](papers/shape/REPRODUCE.txt). Independent review is pending. |
| [Is there a single left-tail constant?](https://dmtcs.episciences.org/en/articles/252) | The [expanded draft](output/pdf/quicksort-shape.pdf#page=16) gives a nonconstant correction with least period 2 log 2 − 1 on the double-log scale and derives the density and tail prefactors. |
| [How often do derivatives change sign?](https://archive.birs.ca/files/2016/16w5048/files/Fill.pdf#page=46) | Let $`s_k`$ count sign changes of $`f^{(k)}`$. The [draft](notes/sign-changes.md) gives $`s_{11}\ge13`$ and $`s_k-k\to\infty`$. The [new count](output/pdf/quicksort-shape.pdf#page=13) gives exactly 1, 2, 3, 4, 5, 6, 7 and 10 simple zeros at orders 1 through 8. The growth rate remains open. |
| [Which sources give almost-sure convergence of symbol costs?](https://arxiv.org/pdf/1202.2601#page=11) | A [weighted sufficient condition](notes/symbol-progress.md#1-an-iterated-logarithm-test) is sharp within a family of tests. A [convergent source outside the test](notes/conjecture-review.md#a-convergent-symbol-source-outside-the-iterated-logarithm-test) proves it is not necessary for individual sources. A full source classification remains open. |
| [How much independence do adaptive pivot draws need?](https://arxiv.org/pdf/1502.05729#page=12) | [The answer depends on traversal](notes/pivot-progress.md). The cases of depth-first traversal skipping singleton draws and largest-first traversal on arbitrary inputs remain open here. |

## Further results on the open questions

The [December conjecture review](notes/conjecture-review.md#status-of-the-remaining-conjectures) records the new proofs and the questions still open across the different models. The [full index](notes/README.md) gives the hypotheses and distinguishes recent extensions from the earlier audits.

| Topic | Proposed result |
|---|---|
| [Convergence rates](notes/rates.md) | Leading constants at scale $`(\log n)/n`$ for Kolmogorov distance and each fixed finite Wasserstein order $`p\ge1`$. |
| [Density derivatives](notes/left-derivatives.md) | Every fixed derivative is eventually positive on the left. Together with the [right-tail argument](notes/right-tail.md) and analyticity, this would imply finitely many real zeros at each order. |
| [Finite arrays](notes/rare-tails.md) | Relative tail probabilities on both sides down to $`e^{-n^{1/8}}`$ using published inputs. The [individual lattice masses](notes/deviations.md) have a separate proof over a narrower range. A [macroscopic right-tail rate and a left lattice obstruction](notes/conjecture-review.md) give explicit regimes of failure. |
| [Divisibility](audit/limit-law.md) | Polynomial square tests exclude every nontrivial i.i.d. convolution root. A [Poisson factor](notes/limit-law.md#5-poisson-convolution-factors) of nonzero jump size $`c`$ exists at some positive intensity exactly when $`0<c<1`$. A [generalized Dickman factor](notes/limit-law.md#two-independent-summands-with-densities) gives two independent summands with densities. |
| [Fair-bit costs](notes/symbol-progress.md#2-the-fixed-size-fair-bit-residual) | Gaussian residuals under the natural coupling. A Poisson sample size changes the leading variance by a logarithmic factor. |
| [Pivot randomness](notes/limited-independence.md) | Three-wise independence suffices for two global schedules. No fixed level suffices for [stable left-first depth-first traversal](notes/pivot-progress.md#1-no-fixed-independence-level-suffices-for-one-depth-first-convention) when each singleton consumes a draw. |
| [64 pivots](notes/pivot-progress.md#2-selection-sort-fails-all-three-64-pivot-extensions) | Straight selection sort for pivots and terminal lists gives a specific counterexample to the proposed finer mean expansion and both distributional rates on a common subsequence. |
| [Repeated keys](notes/equal-keys.md) and [adaptive sorting](notes/adaptive.md) | An additive entropy estimate for arbitrary multiset profiles and a sharp confidence cost for the original ascending-run stopping rule. |
| [Sorting under noise](notes/noise-progress.md) and [selection under noise](notes/noise-find.md) | A density cap alone does not preserve the uniform-noise sorting bound. With stable partitions and pivots between endpoint values, [selecting the maximum](notes/noise-find.md#9-a-fixed-target-already-attains-the-worst-order) already attains the worst-rank order over inputs and capped densities. |

## Other questions worth pursuing

* **Beyond order eight.** How fast does the excess number of derivative sign changes grow? Can the [finite procedure](papers/shape/orders.tex) be made uniform in the derivative order?
* **Finite arrays.** Where does relative approximation break down for [tail probabilities](notes/rare-tails.md) and for [single lattice masses](notes/deviations.md)?
* **Algorithm variants.** For optimal multipivot Quicksort the [conjectured distributional rates](notes/multipivot-leaf-thresholds.md) hold through 25 pivots and can fail for an allowed elementary sorter at every count from 57 onward. Counts 26–56 remain open. The [online repeated-key model](notes/online-multiway-equal-keys.md) has an optimal leading entropy coefficient, equal to 9/5 for two pivots sampled as a pair.

## Beyond uniform pivots

For symmetric beta splits, the centered limiting density has strictly negative log curvature everywhere on open parameter intervals around both 1 and 2. The result at 1 concerns ordinary Quicksort. At 2 the pivot is the median of three uniformly sampled keys at each split. The neighborhoods follow from the uniform tail bounds and continuity on compact spatial intervals. [Median-of-three proof and verifier](research/limiting-densities/median-of-three/beta2_work/README.md) · [Stability theorem](notes/beta-right-curvature.md)
For **every real parameter from 1 to 2**, the limiting density has a unique nondegenerate global maximum. In the $`4\mu_a X_a`$ normalization the log curvature is below $`-1/40`$ throughout $`[-67/32,33/8]`$, which contains more than 97.45% of the probability. The sign between this interval and the two tail cutoffs remains open for intermediate parameters. [Pointwise proof and verifier](notes/beta-interior-window.md) · [Polynomial witnesses through degree 12](notes/beta-one-to-two.md)

The largest symmetric beta parameter with a globally log-concave limiting density is $`a_*`$ in $`(12.0094953987257,12.0094953987259)`$. At $`a_*`$ the log curvature is strictly negative everywhere except at one point near 5.622817253485 in the $`48\mu_a X_a`$ scale. On $`[1449,2100000]`$ it is below $`-7.3\cdot10^{-9}`$. Immediately above $`a_*`$ one interval of positive curvature appears while the density retains a unique peak. Every larger symmetric parameter fails global log-concavity. Whether every smaller parameter is log-concave remains open. [Global proof and verifiers](notes/critical-saddle.md) · [Local crossing](notes/beta-transition.md) · [Variance and an earlier return](notes/return-chords.md#the-largest-increase-of-the-unsmoothed-score)

An earlier return to log-concavity in the homogeneous family would force a simple pole in the normalized split response. The split recursion bounds the remainder after that pole is removed. Allowing the root and descendants to use different parameters gives paths with infinitely many losses and returns to log-concavity while both parameters increase toward the homogeneous threshold. [Analysis of the pole](notes/score-gap-residues.md) · [Bounds by generation](notes/integrating-split-response.md) · [Two-parameter example](notes/subcritical-two-level.md)

Near parameter zero, the entropy-normalized density has strictly negative log curvature on $`[-13/4,5]`$, which contains over 99.945% of its mass for all sufficiently small positive parameters. At a return to global log-concavity near zero, any point of zero curvature would have to lie below the $`5.493\cdot10^{-13}`$ quantile. [Endpoint calculation](notes/beta-zero-window.md) · [Where a return could occur](notes/gaussian-endpoint.md#where-a-subcritical-return-near-zero-would-have-to-occur)

For asymmetric beta splits, the unordered divisions of the keys under $`(a,a+1)`$ and $`(a,a)`$ have identical distributions. The symmetric transition thus appears at three points in the parameter plane. Near each, a smooth curve separates global log-concavity from one interval of positive curvature. Farther out, log-concavity fails whenever $`N=a+b\ge4096`$ and $`|a-b|\le\sqrt N/2`$. [Boundary curves and peak counts](notes/asymmetric-beta.md) · [Failure region and spatial witnesses](notes/asymmetric-beta-concentration.md)

A [finite-tree test](notes/entropy-ranks.md) asks how a small head start changes the rank of one tree among independent copies. These rank probabilities determine the infimum of the parameters where log-concavity fails. For parameters from 12 through the local transition, the [rank inequalities](notes/rank-window.md) hold at every rank for 961 through one billion trees. The same finite tests pass at $`a=12.0094953987259`$, where log-concavity fails. The characterization requires control at arbitrarily large sizes.

The [total decrease in the rank probabilities](notes/transition-singularities.md), after rescaling and taking a limit, detects the local transition even if global log-concavity has already failed. Starting at parameter 1 and moving in either direction, its first loss of smoothness is exactly the first boundary of the log-concave interval. Excluding an earlier loss of smoothness remains open.

In the [near-balanced Dirichlet concentration limit](notes/concentration-modes.md), every arity and finite noncentrality give exactly one peak. With at least three children the limiting log curvature is strictly negative everywhere. The binary concentration family has finitely many log-concavity transitions, and their exact locations remain open.

At [every nonmedian interior Quickselect rank](research/limiting-densities/quickselect/nonmedian-corner.md) the limiting comparison density fails global log-concavity. Its derivative jumps upward at an interior point of positive density. The median case remains open.

## Second adversarial audit

The [eight reports](audit/README.md) cover twelve original notes and an auxiliary lemma. Their findings include a corrected [smoothing hypothesis](audit/transport.md) and a [reversed comparison of two input models](audit/equal-keys.md). The eight subsequent notes are identified in the [research index](notes/README.md). The earlier reports do not certify these extensions.

## Where to start checking

For a short proof, read the [balanced-split recursion](notes/limit-law.md#1-the-left-tail-at-bounded-logarithmic-error). For an exact calculation, compare the [sign-change proof](notes/sign-changes.md) with its [integer verifier](scripts/check_signs.py) and [saved interval](results/signs.txt).

Run `./check.sh` for the offline checks, including the manuscript certificates. [Reproduction instructions](REPRODUCE.md) also cover the numerical experiments and live GitHub rendering check. The [literature record](literature/README.md) describes the arXiv and Hexagon searches, including what the [147-record snapshot](literature/arxiv-index.txt) covers.

[Further limiting-density research](research/limiting-densities/README.md) contains the Quickselect Dickman factor, median-of-three global certificate, dual-pivot tails and ordinary first-pivot mixture.
