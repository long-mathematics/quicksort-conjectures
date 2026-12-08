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
| [Knessl–Szpankowski](https://dmtcs.episciences.org/en/articles/252) and [Fill–Hung, Remark 1.3](https://arxiv.org/pdf/1808.00643#page=3) | Is the bounded left-tail correction constant? What are the prefactors and pointwise derivative signs? | [Proposed pointwise ratios](notes/left-derivatives.md) imply eventual positivity of every fixed derivative on the left. **Still open** are constancy of the [periodic phase](notes/left-refinement.md) and the full multiplicative equivalents. |
| [Knessl–Szpankowski, with corrections](https://arxiv.org/pdf/1903.07775#page=4) | What are the exact right-tail equivalents for the density, survival function, transform and derivatives? | [Proposed proof](notes/right-tail.md) by comparison and repeated smoothing. It leaves one shared positive normalization constant unspecified. |
| [Fill, BIRS problem list](https://archive.birs.ca/files/2016/16w5048/files/Fill.pdf#page=46) | Is the limit density unimodal? Is it log-concave? | **Both open in this review.** A [fixed-spacing inequality](notes/left-derivatives.md#6-how-far-this-goes-toward-log-concavity) holds in the far left tail in the draft. [Numerical evidence and a failed closure argument](notes/limit-law.md) give a candidate mode near $`-0.271636`$. |
| [Fill, same problem list](https://archive.birs.ca/files/2016/16w5048/files/Fill.pdf#page=46) | Is the law infinitely divisible? How often do the derivatives change sign? | The [negative twelfth cumulant](notes/limit-law.md) and [square test](audit/limit-law.md) exclude infinite divisibility and every nontrivial i.i.d. root. [Proposed sign counts](notes/sign-changes.md) give $`s_{11}\ge13`$ and $`s_k-k\to\infty`$. The first exceptional order is unknown. Numerical evidence suggests 8. |
| [Wild, §12](https://www.wild-inter.net/publications/wild-2018.pdf#page=29) | Does the sampled fat-pivot estimate extend to arbitrary multisets? Which entropy handles rare keys? | [Proposed proof](notes/equal-keys.md) with a uniform additive $`O_k(n)`$ remainder, a truncated entropy for discrete sources, and a restricted multiway extension. A ratio claim requires growing entropy. |
| [Holmgren et al., Remark 5](https://arxiv.org/pdf/2503.22334v2#page=4) | Does centered integrability suffice for uniqueness of the multi-pivot fixed point? | [Yes by truncation](notes/variants.md), also a consequence of general smoothing-transform theory. |
| [Holmgren et al., after (2)](https://arxiv.org/pdf/2503.22334v2#page=3) | Do the fine mean expansion and both convergence bounds extend to all fixed pivot counts? | [Specified counterexample](notes/pivot-progress.md#2-selection-sort-fails-all-three-64-pivot-extensions) at 64 pivots. Straight selection sort for both pivots and terminal lists fails all three extensions on a common subsequence, according to the draft. |
| [Fill, Remark 3.2(f)](https://arxiv.org/pdf/1202.2601#page=11) | When do normalized symbol costs converge almost surely? | [Proposed iterated-logarithm test](notes/symbol-progress.md) for fixed and Poisson sample sizes. Any asymptotically smaller weight in this family admits counterexamples. A criterion for individual sources remains open. |
| [Fouz et al., conclusion](https://arxiv.org/pdf/0904.3898) | Can a density cap replace uniform additive noise with reciprocal width? | For [sorting](notes/noise-progress.md), the proposed transfer fails in general and holds under unimodality. [Worst-rank Find](notes/noise-find.md) retains the bound for every capped density. The sharper median bound [fails in general](notes/smoothed.md). For log-concave noise the [draft](notes/noise-find.md#6-sharp-dependence-as-the-width-approaches-two) gives linear cost at each fixed cap below $`1/2`$ and sharp dependence up to that boundary. |
| [Sen, §5.1](https://arxiv.org/pdf/2506.08261v3) | How much does high confidence cost? What if almost all runs are singletons? Can the sort work in place? | [Proposed bounds and construction](notes/adaptive.md) for distinct keys. Two rotated halves require an extra $`n\log n/\log\log n`$ scale for polynomial confidence under the original test. |
| [Sen, §5.1](https://arxiv.org/pdf/2506.08261v3) | Can a sort adapt to the entropy of shuffled monotone subsequences? | **Covered in later work** for distinct keys by [SkeletonSort, October 2026](https://arxiv.org/pdf/2610.15828v1). [Our draft](notes/adaptive.md) adds a high-probability argument. |

## Other questions worth pursuing

| Question | Evidence and remaining gap |
|---|---|
| How many independent pivot choices are necessary? | [Three-wise for global schedules](notes/limited-independence.md) in the draft. For [adaptive draws](notes/pivot-progress.md), no fixed level works for stable left-first depth-first traversal with singleton draws. Pairwise suffices for largest-first on monotone inputs. Largest-first on arbitrary inputs and depth-first without singleton draws remain open here. |
| What is the limiting variance of fair-bit comparisons? | [Bindjeme–Fill](https://arxiv.org/pdf/1201.6444) prove positivity. The proposed [covariance series](notes/symbols.md) gives $`2.191382478966\le V\le 2.191382485028`$. The [residual note](notes/symbol-progress.md) gives Gaussian limits at different scales for fixed and Poisson sizes. A closed form for $`V`$ remains unknown here. |
| How far into the tails does a finite array follow the limit? | The [polynomial range](notes/deviations.md) includes relative errors for individual lattice masses. A [martingale bound](notes/rare-tails.md) extends relative **tail probability** estimates to stretched-exponential levels. The optimal ranges remain open. |
| Which implementation details change the conclusions? | See the [specified multi-pivot example](notes/pivot-progress.md), [equal-key partition models](notes/equal-keys.md), [noise shapes](notes/noise-progress.md) and [adaptive stopping rules](notes/adaptive.md). A result for an entire class need not give the sharp answer for a specific program. |

## Further results on the open questions

The following drafts extend the work covered by the [second audit](audit/README.md). They have not received independent peer review.

* **Density and tails.** [Stopping the recursion by mass](notes/left-derivatives.md) gives the proposed left-tail ratio $`f^{(k)}(-x)\sim I'(x)^k f(-x)`$ for each fixed $`k`$. Together with [the right tail](notes/right-tail.md) and analyticity, this would imply finitely many real zeros for each derivative. The [lower bounds on sign changes](notes/sign-changes.md) are independent of these derivative asymptotics. The [finite-array estimate](notes/rare-tails.md) covers both tails down to $`e^{-n^{1/8}}`$ using published inputs. Two extensions use the draft tail results.
* **Symbol comparisons.** For fair bits the proposed [residual law](notes/symbol-progress.md) gives variance asymptotic to $`2n(\log n)^3/(3(\log 2)^2)`$ at fixed size. A Poisson clock changes this to $`t(\log t)^4/(\log 2)^2`$. Both statements concern the same coupling to the limiting random variable.
* **Pivot rules.** The [adaptive construction](notes/pivot-progress.md) forces expected cost $`\Omega_k(n^{1+1/(2k+4)})`$ for every fixed independence level $`k`$ under the stated depth-first convention. The same note analyzes a fully specified 64-pivot algorithm.
* **Noise.** The proposed sharp worst expected sorting cost is $`\Theta(n\log n+\min\{n^2,n\sqrt{n\phi}\})`$ over shifts in the unit interval and common noise densities capped by $`\phi`$. See the [upper bound and first-pivot example](notes/noise-progress.md), the [matching median-of-three example](notes/noise-median-lower.md) and the [separate selection bounds](notes/noise-find.md). All these algorithms partition stably.

## Second adversarial audit

The [audit index](audit/README.md) covers all twelve original notes and a new [bound for mixed noise bands](notes/bands.md). Four parallel reviews examined the eight remaining notes. The [limit-law audit](audit/limit-law.md) derives a second cumulant recurrence and excludes even a convolution square root by exact arithmetic. The [multi-pivot audit](audit/variants.md) gives simultaneous failure of three conjectured refinements for one implementation. The [symbol-cost audit](audit/symbols.md) checks the covariance formula against the original integral. The [adaptive and noise audit](audit/adaptive.md) examines the algorithm and input assumptions behind each bound.

The first four reviews covered convergence rates, the right tail, equal keys and limited independence. No fatal gap was found in the four main claims within their stated models. Two overbroad statements did fail. The smoothing lemma needs a fixed bump exponent. The comparison of multiset and i.i.d. expectations in Wild §3.3 reverses for a one-record pivot sample under Algorithm 1. The [direct entropy argument](notes/equal-keys.md) does not depend on that comparison.

## Where to start checking

The shortest proofs to audit are the left-tail recursion, integrable fixed-point uniqueness and the monotone-chain argument for three-wise independence. The most consequential longer steps are the random-scale smoothing construction in [the transport note](notes/rates.md), the tail kernel and boundary comparison in [the right-tail note](notes/right-tail.md), and the nested-interval covariance equation in [the symbol note](notes/symbols.md).

The [literature record](literature/README.md) explains which earlier open questions are already settled and which search limitations remain. The [mathematical checks](REPRODUCE.md) run offline. The optional browser check verifies the public GitHub pages.
