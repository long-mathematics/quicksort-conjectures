# Second adversarial proof audit

The [shape proof audit](shape.md) reviews the separate computer-assisted draft, the first excess zeros and the oscillation in the left tail.

The final manuscript audits cover [Papers 1 and 2](manuscripts.md) and [Paper 3 on convergence rates](convergence-rates.md). They record proof dependencies, citation checks and the limits of the results.

The reports below describe the versions reviewed at the two linked baselines. The [research index](../notes/README.md) distinguishes eight later notes, including the [specified 64-pivot example](../notes/pivot-progress.md#2-selection-sort-fails-all-three-64-pivot-extensions). Links labeled **Later results** in individual reports point beyond the original audit scope.

## Remaining eight notes

**8 December 2026** · [Baseline c262c06](https://github.com/long-mathematics/quicksort-conjectures/tree/c262c06) · [Reproduction instructions](../REPRODUCE.md)

The second round covered the twelve original research notes and one auxiliary lemma. The four reports below review the eight outside the initial group. They distinguish general proofs from finite tests and numerical evidence. All revised claims remain AI-assisted research drafts awaiting independent mathematical review.

| Report and notes | Main outcome | Limits |
|---|---|---|
| [Limit law](limit-law.md) · [shape and cumulants](../notes/limit-law.md) · [left tail](../notes/left-refinement.md) | A second cumulant recurrence and integer square tests rule out every nontrivial i.i.d. convolution root. The left-tail argument gives a quantitative one-sided bound in terms of its periodic rate. | Nonidentical convolution factors, the first excess derivative sign change, unimodality, log-concavity and constancy of the phase are unresolved here. |
| [Symbols](symbols.md) · [convergence and variance](../notes/symbols.md) · [endpoint](../notes/endpoint.md) | Checked the level filtrations and the rare-event construction. A telescoping sum gives the limiting one-sided covariance term exactly. Direct integration reproduced a variance near 2.191382479. | The variance enclosure relies on the recursion proof. The counterexample uses independent, nonstationary symbols. |
| [Rates and deviations](variants.md) · [multi-pivot](../notes/variants.md) · [finite arrays](../notes/deviations.md) | One fixed implementation among four at 64 pivots must fail the proposed mean expansion and both rate families along the same subsequence. A crossing argument removes the need for precise tail equivalents in the local estimate. | The argument does not name the failing implementation. The faster relative error rate still uses the [transport proof](../notes/rates.md). |
| [Adaptive sorting and noise](adaptive.md) · [adaptive](../notes/adaptive.md) · [smoothed](../notes/smoothed.md) · [band lemma](../notes/bands.md) | Checked stopping rules, entropy bounds and the workspace construction. A new rank-interval argument also gives a lower bound for stable median-of-three sorting under bounded-density noise. | The sorting examples vary the density cap with input size. Only the median-selection example uses one fixed density. |

## First four notes

**7 December 2026** · [Baseline 61755ea](https://github.com/long-mathematics/quicksort-conjectures/tree/61755ea) · [Run the checks](../REPRODUCE.md)

Four parallel reviews tried to disprove the highlighted claims, checked the models against the original sources, and examined the points where the estimates might fail. The results below describe internal AI-assisted review. None of the four main claims required withdrawal. All remain research drafts pending independent review.

| Claim | What the audit found | Scope retained |
|---|---|---|
| [Convergence rates](transport.md) · [proof](../notes/rates.md) | A constant uniform over the family of smoothing bumps is impossible. The proof now fixes the bump exponent for each $`p`$, includes both terms at tied splits and proves high-frequency decay directly. | Uniform first correction for the CDF and lattice masses, and minimal transport asymptotics for every **fixed finite** $`p\ge1`$. No uniformity in $`p`$. |
| [Right-tail equivalents](right-tail.md) · [proof](../notes/right-tail.md) | Checked the corrected normalization, cutoff, tilt, signed derivatives, and propagation from a short interval. The proof now distinguishes symmetry of the density identity from positivity of the comparison operator. | Limiting law, fixed derivative order. The positive multiplier remains unspecified. The numerical surrogate tests a cancellation only. |
| [Equal keys](equal-keys.md) · [proof](../notes/equal-keys.md) | Derived the reverse of a separate fixed-profile versus i.i.d. comparison at $`k=1`$. The direct proof avoids it. A symmetric rank argument gives at most six expected visits per size band for a median. | Stable three-way partition, fixed odd sample size, uniform additive $`O_k(n)`$ error. A ratio conclusion requires growing entropy. |
| [Limited independence](limited-independence.md) · [proof](../notes/limited-independence.md) | Repeats and adversarial cleanup do not break first-hit order. Bounding triples without conditioning on an empty block preserves the three-wise argument. A second proof recovers the pairwise upper bound. | Expected **key comparisons** in two global precomputed schedules. The fixed-independence question for indices sampled within changing subarrays remains separate. |

## What failed and what it changes

The [smoothing counterexample](transport.md) concerns an intermediate uniformity interpretation. The corrected lemma is sufficient because the construction chooses a single bump for each exponent. The rate theorem has the same statement.

The [input-model discrepancy](equal-keys.md) concerns the comparison in [Wild §3.3](https://arxiv.org/pdf/1608.04906v4#page=11). Under Algorithm 1 with $`k=1`$, two different keys always cost three comparisons. Two fair independent keys cost $`5/2`$ on average. The audit proves a positive discrepancy for every profile with at least two distinct key values and shows it can grow linearly. This leaves Wild's i.i.d. Theorem 5.1 and the direct fixed-profile proof separate.

## Evidence limits

The [test suite](../REPRODUCE.md) includes a separate check for each of these first four reports. The transport calculations at sizes through 64 are exact before the final normalization, yet the observed ratios are still far from the proposed limits. The right-tail test uses a two-point random variable to isolate the mean-dependent coefficient. Neither is numerical verification of the asymptotics. The other two new programs exhaust small cases and test model assumptions. The arguments in the linked notes carry the general claims.
