# Second adversarial proof audit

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

The [nine-program suite](../REPRODUCE.md) includes four new checks, one per report. The transport calculations at sizes through 64 are exact before the final normalization, yet the observed ratios are still far from the proposed limits. The right-tail test uses a two-point random variable to isolate the mean-dependent coefficient. Neither is numerical verification of the asymptotics. The other two new programs exhaust small cases and test model assumptions. The arguments in the linked notes carry the general claims.
