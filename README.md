# Quicksort conjectures

**Research register · 8 December 2026**
[Second proof audit](audit/README.md) · [Literature search](literature/README.md) · [arXiv search snapshot](literature/arxiv-index.txt) · [Reproduce the checks](REPRODUCE.md)

This repository tracks mathematical questions about Quicksort and records proof attempts and their audits. It contains **AI-assisted research drafts**. The proposed proofs and counterexamples need independent mathematical review. No priority claim is made. A computational check covers only the stated calculation.

Three distinctions matter. The classical model uses distinct keys and a uniform pivot at each call. A prescribed stream of dependent priorities is a different model. For repeated keys the partition rule matters as much as the pivot rule. Even for ordinary Quicksort the error under a particular coupling can be much larger than the minimum over all couplings.

## Major conjectures and explicit open questions

The first column identifies the source of each question. The last column describes this repository's assessment, separately from the published record.

| Source | Question | Current assessment |
|---|---|---|
| [Fill–Janson, revised p. 3](https://www.ams.jhu.edu/~fill/papers/quick_asy.pdf#page=4) | Are the Kolmogorov and minimal $`L^p`$ distances of order $`(\log n)/n`$? | [Proposed proof](notes/rates.md) with limiting constants for each fixed finite $`p\ge1`$ and a first lattice correction. |
| [Fill–Hung, p. 5](https://arxiv.org/pdf/1903.07775#page=5) | Can the extra $`\log\log x`$ in the left-tail lower bounds be removed? | [Short proposed proof](notes/limit-law.md) using summable losses in balanced splits. Covers the density and derivative suprema. |
| [Knessl–Szpankowski](https://dmtcs.episciences.org/en/articles/252) and [Fill–Hung, Remark 1.3](https://arxiv.org/pdf/1808.00643#page=3) | Is the bounded left-tail correction constant? What are the prefactors and pointwise derivative signs? | **Open.** [Partial result](notes/left-refinement.md) reduces the constant question to a continuous periodic function, possibly constant. |
| [Knessl–Szpankowski, with corrections](https://arxiv.org/pdf/1903.07775#page=4) | What are the exact right-tail equivalents for the density, survival function, transform and derivatives? | [Proposed proof](notes/right-tail.md) by comparison and repeated smoothing. It leaves one shared positive normalization constant unspecified. |
| [Fill, BIRS problem list](https://archive.birs.ca/files/2016/16w5048/files/Fill.pdf#page=46) | Is the limit density unimodal? Is it log-concave? | **Both open in this review.** [Numerical evidence and a failed closure argument](notes/limit-law.md) give a candidate mode near $`-0.271636`$. |
| [Fill, same problem list](https://archive.birs.ca/files/2016/16w5048/files/Fill.pdf#page=46) | Is the law infinitely divisible? How often do the derivatives change sign? | [Negative answer](notes/limit-law.md) to infinite divisibility by an exact negative 12th cumulant. A [stronger square test](audit/limit-law.md) excludes every nontrivial i.i.d. convolution root. A [general theorem](https://arxiv.org/pdf/1910.07752#page=3) implies that for some $`k\ge1`$, $`f^{(k)}`$ changes sign more than $`k`$ times. The first exceptional order is unknown here. |
| [Wild, §12](https://www.wild-inter.net/publications/wild-2018.pdf#page=29) | Does the sampled fat-pivot estimate extend to arbitrary multisets? Which entropy handles rare keys? | [Proposed proof](notes/equal-keys.md) with a uniform additive $`O_k(n)`$ remainder, a truncated entropy for discrete sources, and a restricted multiway extension. A ratio claim requires growing entropy. |
| [Holmgren et al., Remark 5](https://arxiv.org/pdf/2503.22334v2#page=4) | Does centered integrability suffice for uniqueness of the multi-pivot fixed point? | [Yes by truncation](notes/variants.md), also a consequence of general smoothing-transform theory. |
| [Holmgren et al., after (2)](https://arxiv.org/pdf/2503.22334v2#page=3) | Do the fine mean expansion and both convergence bounds extend to all fixed pivot counts? | [Proposed counterexample](notes/variants.md) to universality over the allowed small-list sorters at 64 pivots. One of four base sorters fails all three claims on the same subsequence. Which one remains unknown. |
| [Fill, Remark 3.2(f)](https://arxiv.org/pdf/1202.2601#page=11) | When do normalized symbol costs converge almost surely? | [Proposed sufficient condition](notes/symbols.md) covering fair bits and a [counterexample at the weaker endpoint](notes/endpoint.md) using nonstationary sources. |
| [Fouz et al., conclusion](https://arxiv.org/pdf/0904.3898) | Can a density cap replace uniform additive noise with reciprocal width? | [Proposed counterexamples](notes/smoothed.md) for first-pivot sorting with a varying cap and median selection with one fixed density. The [band lemma](notes/bands.md) extends the sorting obstruction to stable median-of-three partitioning. |
| [Sen, §5.1](https://arxiv.org/pdf/2506.08261v3) | How much does high confidence cost? What if almost all runs are singletons? Can the sort work in place? | [Proposed bounds and construction](notes/adaptive.md) for distinct keys. Two rotated halves require an extra $`n\log n/\log\log n`$ scale for polynomial confidence under the original test. |
| [Sen, §5.1](https://arxiv.org/pdf/2506.08261v3) | Can a sort adapt to the entropy of shuffled monotone subsequences? | **Covered in later work** for distinct keys by [SkeletonSort, October 2026](https://arxiv.org/pdf/2610.15828v1). [Our draft](notes/adaptive.md) adds a high-probability argument. |

## Other questions worth pursuing

| Question | Evidence and remaining gap |
|---|---|
| How many independent pivot choices are necessary? | [Knudsen–Stöckel, Table 2](https://arxiv.org/pdf/1502.05729) leaves gaps. Our [proposed threshold](notes/limited-independence.md) is three-wise for both precomputed models. The pairwise worst case costs order $`n\log^2 n`$. **Adaptive index draws** remain open here for fixed independence. |
| What is the limiting variance of fair-bit comparisons? | [Bindjeme–Fill](https://arxiv.org/pdf/1201.6444) prove positivity. Our [covariance series](notes/symbols.md) gives $`2.191382478966\le V\le 2.191382485028`$ conditional on the derivation. A sharp residual law and more general almost-sure criteria remain to be found. |
| How far into the tails does a finite array follow the limit? | The [relative-error note](notes/deviations.md) treats all fixed polynomial probability levels. A direct density lower bound now gives relative local errors without assuming the precise tail equivalents. Much rarer events require different control. |
| Which implementation details change the conclusions? | See the [multi-pivot oscillation](notes/variants.md), [equal-key partition models](notes/equal-keys.md), [noise shapes](notes/smoothed.md) and [adaptive stopping rules](notes/adaptive.md). A result for an entire class need not give the sharp answer for a specific program. |

## Second adversarial audit

The [audit index](audit/README.md) covers all twelve original notes and a new [bound for mixed noise bands](notes/bands.md). The latest four parallel reviews examined the eight remaining notes. The [limit-law audit](audit/limit-law.md) derives a second cumulant recurrence and excludes even a convolution square root by exact arithmetic. The [multi-pivot audit](audit/variants.md) gives simultaneous failure of three conjectured refinements for one implementation. The [symbol-cost audit](audit/symbols.md) checks the covariance formula against the original integral. The [adaptive and noise audit](audit/adaptive.md) examines the algorithm and input assumptions behind each bound.

The first four reviews covered convergence rates, the right tail, equal keys and limited independence. No fatal gap was found in the four main claims within their stated models. Two overbroad statements did fail. The smoothing lemma needs a fixed bump exponent. The comparison of multiset and i.i.d. expectations in Wild §3.3 reverses for a one-record pivot sample under Algorithm 1. The [direct entropy argument](notes/equal-keys.md) does not depend on that comparison.

## Where to start checking

The shortest proofs to audit are the left-tail recursion, integrable fixed-point uniqueness and the monotone-chain argument for three-wise independence. The most consequential longer steps are the random-scale smoothing construction in [the transport note](notes/rates.md), the tail kernel and boundary comparison in [the right-tail note](notes/right-tail.md), and the nested-interval covariance equation in [the symbol note](notes/symbols.md).

The [literature record](literature/README.md) explains which earlier open questions are already settled and which search limitations remain. The [mathematical checks](REPRODUCE.md) run offline. The optional browser check verifies the public GitHub pages.
