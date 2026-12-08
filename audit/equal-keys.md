# Audit of the arbitrary-profile comparison bound

**Baseline** [61755ea, equal keys](https://github.com/long-mathematics/quicksort-conjectures/blob/61755ea/notes/equal-keys.md) · [Revised proof](../notes/equal-keys.md) · 7 December 2026

**Verdict.** The fixed-$`k`$ additive estimate survived this pass. We found a false auxiliary inequality in the literature, independent of this argument. We also replaced the original exponential visit bound by six visits in expectation per band for the single-median rule. No ratio claim at bounded entropy is justified.

## An attempted shortcut fails in the opposite direction

[Wild, Algorithm 1 and §3.3](https://arxiv.org/pdf/1608.04906v4#page=11) compares the fixed-multiset model to i.i.d. sampling at the empirical frequencies. The direction stated there is false for $`k=1`$ under the paper's scan convention. We use the first record as pivot, no median-selection cost and a scan even for a singleton. For profile $`(1,1)`$ the cost is always three. With two independent fair draws half the inputs have equal keys and cost two, giving expectation $`5/2`$. This observation concerns the inequality in §3.3. It does not refute the i.i.d. estimate in Theorem 5.1.

The convention matters. [Wild §4.2](https://arxiv.org/pdf/1608.04906v4#page=12) also recounts Sedgewick's formula with $`n-u`$ in place of $`n`$ for the within-value contribution, where $`u`$ is the number of distinct keys present. That convention omits one self-comparison per value. The two-record example would then give equality. Even then the direction fails for $`(2,2)`$, where the difference is $`1/2-2(1/2)^4=3/8`$ after accounting for the random number of values present.

Here is an exact expression for the discrepancy using Algorithm 1. For fixed positive multiplicities $`x_i`$ summing to $`n`$, set $`p_i=x_i/n`$, $`s_{ij}=\sum_{i\le l\le j}p_l`$. For $`k=1`$,

```math
\mathbb E C_x-\mathbb E C_{n,p}
=2\sum_{i < j}\frac{p_i p_j}{s_{ij}^2}\left[1-(1-s_{ij})^n\right].
```

Every value contributes its multiplicity once on its own pivot scan. For distinct values $`i<j`$, the earliest record in the inclusive interval determines any comparison between the two groups. If it is of type $`i`$, all $`x_j`$ records are scanned against it, and vice versa. An interior type separates the endpoints. Thus the fixed expectation is $`n+2n\sum_{i<j}p_i p_j/s_{ij}`$.

In the random profile let $`B`$ be the count in that interval. Given $`B=b\ge1`$, the expected product of endpoint counts is $`b(b-1)p_i p_j/s_{ij}^2`$ by multinomial sampling. Divide by $`b`$, double and average, using $`\mathbb E(B-1)_+=ns_{ij}-1+(1-s_{ij})^n`$. Empty intervals contribute zero. Subtracting gives the formula.

The difference is positive with at least two values and less than $`2n`$. Indeed for each fixed $`i`$, $`p_j/s_{ij}^2\le1/s_{i,j-1}-1/s_{ij}`$, so the sum after multiplication by $`p_i`$ is less than one. For all distinct keys the adjacent pairs alone give at least $`(n-1)(1-e^{-2})/2`$. Therefore a **linear** discrepancy is possible. Even the two equally frequent values at large even $`n`$ give a strict difference of $`1/2`$. An additive $`O(n)`$ estimate can hold in both models despite this sign reversal.

## Where the direct proof was stressed

| Objection | Resolution |
|---|---|
| Reusing a sample prefix might bias the strict children. | Conditional on a specified pivot **value**, the event only constrains the three-color word of the permutation. The strict subwords are still uniform and independent. Revealing named records or median-selection comparisons would require a different argument. Wild's Algorithm 1 retains order. |
| Sampling almost the whole list makes rejection conditioning extremely rare. | For a bounded statistic, the difference between conditional and unconditional means is the probability of rejection times a difference of two conditional means. There is no division by the acceptance probability in the bound. |
| A pivot tie may occupy most or all of the parent. | Its full mass enters the ternary entropy identity. The comparison with a continuous cut uses an independent test point. The equal-block membership bit costs at most its binary entropy. |
| Selecting a rare value at a visit biases the remaining number of visits. | Sum over pre-split indicators, with no conditioning on the final visit count. The hypergeometric median law gives success probability at least $`1/2`$ at every visit. Its central interval bounds **both** child sizes. |
| Pivot ranks in the multiway extension need not include a median. | The six-visit argument is restricted to the median. The revised extension separately uses a lower bound on the probability all sample ranks are central, and charges coincident sampled pivots by the sample-pair union bound. |
| A countable i.i.d. source may have infinite Shannon entropy. | The sampled record has size-biased multiplicity $`1+\mathrm{Bin}(n-1,p_i)`$. Both the truncated and empirical entropies are bounded by $`\ln n`$. Their expected difference lies in $`[0,\ln 2]`$ independently of the alphabet. |

## Exact regression

[The program](../code/equal_keys_check.py) exhausts all ordered-alphabet words up to order-preserving relabeling for $`1\le n\le7`$. At each odd feasible sample size it checks every realized pair of child words against the hypergeometric pivot mass times the product of uniform child probabilities. It compares full recursive scan totals with an independent rational recurrence. It separately enumerates all realized multinomial profiles, including missing values, to check the displayed difference for $`k=1`$. [Saved output](../results/equal-keys.txt).

The finite checks exclude implementation-specific median-selection and insertion-sort costs. The proof absorbs them with constants depending on $`k`$. They do not test a growing sample size, a reordered sample prefix or Java's partition policies.
