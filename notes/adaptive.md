# Adaptive stable Quicksort

These are proposed arguments for review concerning [Sandeep Sen, *Quick(er)sort and optimal adaptivity*, version 3, §§3–5.1](https://arxiv.org/pdf/2506.08261v3). They concern permutations of **distinct keys**. See the [internal proof audit](../audit/adaptive.md) for the model checks and finite regressions. No priority or external verification is claimed.

Sen's Figure 7 checks whether a subarray is sorted and, if necessary, partitions stably around a uniform random pivot. For a permutation $`\pi`$, let $`q=\pi^{-1}`$ list input positions in increasing key order. The maximal increasing runs of $`q`$ are the rank intervals called maximal $`\alpha`$-sorted subsequences by Sen. Write $`n_i`$ for their lengths and $`H=\sum_i(n_i/n)\log(n/n_i)`$ using natural logs. Sen's Theorem 15 gives the expected $`O(n(1+H))`$ comparison bound. Section 5.1 asks about inverse-polynomial failure probabilities, many singleton runs, in-place implementation and more general shuffled subsequences.

## 1. What polynomial confidence costs

Let $`W`$ be the sum of the sizes of the nodes actually partitioned. Pivot comparisons in the usual implementation equal $`W`$ minus the number of pivots, and total work including sortedness checks is $`O(W+n)`$. Terminal subarrays are disjoint. We use fresh uniform pivot choices at active nodes. The sharp quantile below concerns $`W`$. Its constant need not apply to implementation-dependent costs such as sortedness scans.

**Proposed bound.** For every $`\varepsilon>0`$ there is a constant $`B_\varepsilon`$ such that, uniformly over permutations for all sufficiently large $`x`$,

```math
\Pr\{W>B_\varepsilon n(1+H)+(1+\varepsilon)(n+1)x\}
\le \exp[-x\log(x/2)+x].
```

In particular, failure probability $`n^{-A}`$, for any fixed $`A>0`$, is attainable at cost

```math
O_A\left(n(1+H)+n\frac{\log n}{\log\log n}\right).
```

For bounded entropy the extra scale is necessary in the worst case. There is even a two-run family on which the $`(1-n^{-A})`$ quantile of $`W`$ is asymptotic to $`A n\log n/\log\log n`$. A constant multiple of the expectation bound alone can fail with probability bounded away from zero. The paper poses a direction for further work, so this last statement addresses one interpretation of that direction.

### Lower bound

For even $`n`$, rotate the two sorted halves to obtain $`(n/2+1,\ldots,n,1,\ldots,n/2)`$. The entropy is $`\log 2`$. On the branch retaining both sides of the inversion, require each of the first $`r`$ pivot ranks to lie in the lowest $`b`$ ranks of the current subproblem. If $`rb < n/2`$, stable partitioning leaves both halves represented and the subproblem unsorted at each step. The event has probability at least $`(b/n)^r`$ and forces $`W\ge r(n-rb)`$. Each step drops at most $`b`$ ranks from the low end. The other child is already sorted. This calculation needs no assumption about the traversal order of the two children.

For any fixed multiplier choose $`r`$ sufficiently large but fixed and $`b=\lfloor n/(4r)\rfloor`$. This already excludes failure probability tending to zero. For the sharper result take $`r=\lfloor (A-\delta)\log n/\log\log n\rfloor`$ with $`0 < \delta < A`$ and $`b=\lfloor n/(r\log r)\rfloor`$. The event has probability at least $`n^{-A+\delta+o(1)}`$ and costs at least $`(1-o(1))rn`$. The upper bound with $`x=(A+\delta)\log n/\log\log n`$ and then $`\varepsilon,\delta\downarrow0`$ matches it.

### Upper bound by comparison with unpruned Quicksort

For rank $`a`$ let $`d_a`$ be its distance to the nearer end of its original run, counting itself. Give it potential $`[\log(m/d_a)]_+`$ while its current subproblem has size $`m`$, and zero when removed. At a partition let $`G`$ be the potential decrease, counting the two children before their tests. Along every path the potential never increases. Summing decreases over the tree gives at most

```math
\sum_a\log(n/d_a)\le nH+O(n),
```

since in each run of length $`b`$ every distance occurs at most twice and $`\sum_{j=1}^b\log(b/j)\le b`$.

Every active node crosses an original run boundary by stability. Indeed its ranks form a contiguous interval, and an interval inside a single run would pass the stopping test. With respect to any such boundary, at least $`\lfloor m/2\rfloor`$ of its ranks have $`d_a\le m/2`$. To see this, take the closest up to $`\lfloor m/2\rfloor`$ ranks on each side. Consequently if both children have size at most $`(1-\rho)m`$ for $`0 < \rho < 1/2`$, then $`G\ge\lfloor m/2\rfloor\log(1/(1-\rho))`$. For each counted rank the old potential is at least $`\log 2`$. If the new positive part vanishes, including at the pivot, the decrease is at least $`\log 2`$. Otherwise the decrease is the log of the size ratio.

Write $`\kappa_m=2(m+1)H_m-4m`$ for the ordinary expected comparisons, with $`H_m`$ harmonic. At an active split of sizes $`l,r`$, $`l+r=m-1`$, define its centered toll

```math
D=m-1+\kappa_l+\kappa_r-\kappa_m.
```

Uniformly over the split, $`D/m=g(l/m)+O(\log(m+1)/m)`$, where $`g(u)=1+2u\log u+2(1-u)\log(1-u)`$. This follows by expanding the harmonic numbers, with $`0\log0=0`$ and a possible one-index shift costing $`O(\log(m+1))`$ before division. Since $`g`$ is continuous and equals one at both endpoints, choose $`\rho`$ so small that when one child exceeds $`(1-\rho)m`$, for all large $`m`$ we have $`(1+\varepsilon)D\ge m`$. For the remaining splits use the bound on $`G`$ and the uniform lower bound $`D\ge-Cm`$. Increasing a constant for finitely many small sizes gives

```math
m\le C_\varepsilon(G+1)+(1+\varepsilon)D.
```

Sum over at most $`n`$ pivots. Couple the algorithm with ordinary Quicksort by continuing below every sorted terminal node with fresh independent randomness. Given the revealed pruned tree $`\mathcal F`$, the remaining expected costs are precisely $`\kappa_m`$ at the terminal sizes. Telescoping gives $`\sum D=\mathbb E[K_n-\kappa_n\mid\mathcal F]`$, where $`K_n`$ is the full comparison count. By conditional Jensen and [Fill and Janson, *Quicksort asymptotics*, (7.1) and Theorem 7.1](https://arxiv.org/pdf/math/0105248),

```math
\mathbb E\exp\left(\frac{\lambda\sum D}{n+1}\right)
\le \mathbb E\exp\left(\frac{\lambda(K_n-\kappa_n)}{n+1}\right)
\le \exp(2e^\lambda)
```

for all sufficiently large $`\lambda`$, uniformly in $`n`$. The normalization by $`n+1`$ is exactly the one used in that theorem. Chernoff's inequality with $`\lambda=\log(x/2)`$ proves the claim. Taking expectations of the deterministic inequality also gives an alternative proof of the entropy expectation bound.

## 2. Many singleton runs and a modified stopping test

**Proposed result.** For an ordered list of maximal ascending run lengths in $`q`$, keep each length at least two and replace each consecutive stretch of singleton runs by one block of the combined length. Denote the resulting lengths by $`b_1,\ldots,b_j`$ and put

```math
E(b)=\sum_i b_i\log(n/b_i).
```

The worst-case comparison complexity on this class, among comparison sorts correct on all permutations, is $`\Theta(n+E(b))`$. For an unordered multiset of lengths use the maximum of $`E(b)`$ over possible orders. One algorithm obtains the upper bound on every input without being told its type. The constants are absolute.

**Upper bound.** Each collapsed singleton stretch is decreasing in $`q`$. Check each subproblem for both sorted and reverse-sorted order, reversing the latter, then use stable balanced median partition if neither holds. Every active node crosses a block boundary. The preceding potential argument with these blocks and balanced splits gives $`O(n+E(b))`$ work. A median can be selected in a separate copy to preserve the original order. Uniform random pivots give the same bound in expectation and the preceding upper tail with $`nH`$ replaced by $`E(b)`$.

**Lower bound.** Initially assign the values $`1,\ldots,n`$ to the blocks of $`q`$, increasing within the long runs and decreasing within the singleton stretches. There are $`M=n!/\prod b_i!`$ arrangements. To enforce every remaining required descent, treat each gap between successive long runs as a chain consisting of the last entry of the preceding long run, the $`t`$ intervening singletons, and the first entry of the following long run. This includes $`t=0`$. At the two outer ends include only the available endpoint. Sort each chain in decreasing order. The chains are disjoint because long runs have at least two entries. Each last entry of a long run can only increase and each first entry can only decrease, preserving all internal ascents. Every resulting permutation has exactly the prescribed runs.

For each chain, to reconstruct a preimage one need only choose the original one or two endpoint values. The singleton entries were already ordered. Thus there are at most $`(t+2)^2`$ choices, and the product of these bounds is $`\exp(O(n))`$. When there are no long runs there is a single permutation and $`E(b)=0`$. Otherwise the logarithm of the class size is at least $`\log M-O(n)\ge E(b)-O(n)`$ by factorial bounds. In addition, every leaf of an all-input comparison sort on distinct keys needs at least $`n-1`$ comparisons, since otherwise the comparison graph is disconnected. Combining the two bounds gives $`\Omega(n+E(b))`$. The same order applies to worst-case expected comparisons for always-correct randomized sorts by averaging decision trees over the uniform class. For unordered lengths, the hardest ordered subclass suffices for the lower bound.

**Consequence for $`k=n-r`$ with $`r=o(n)`$.** Here $`k`$ counts maximal increasing runs of the inverse permutation. The matching worst-case order below is for the class specified by $`k`$ alone. There are at most $`r`$ long runs and at most $`r+1`$ singleton stretches, giving $`O(n(1+\log(r+1)))`$. For a matching subclass take $`r`$ runs of length two and distribute $`n-2r`$ singletons as evenly as possible over the $`r+1`$ gaps. Each gap has size at most $`2n/(r+1)`$ and their total size is $`n-o(n)`$. This proves the matching order, including the linear case when $`r`$ stays bounded. The unmodified ascending-only stopping test still performs poorly on a decreasing permutation.

## 3. Constant workspace for the randomized version

The following reduction uses the word-RAM model of [Katajainen and Pasanen (1992)](https://doi.org/10.1007/BF01994842) for linear-time constant-workspace stable partitioning, and adapts the stopper technique of [Katajainen and Pasanen (1994), §6](https://hjemmesider.diku.dk/~jyrki/Paper/acta-1994.pdf). Assume a uniform random index is available. Use one-based indices. The pivot is read without reordering the input and saved in one extra record. A stable split into smaller, equal and greater keys takes two applications of the binary stable partition primitive, with no pivot swap beforehand. The construction applies to either stopping test above. We assume constant-time word shifts and constant-time uniform index generation for the time bound. The key comparison count does not charge random-bit generation.

Use two extra cells after the array containing equal sentinels greater than all keys. If there is no sentinel value, keep the two current sentinel positions in two index words, updating them on swaps. The extra cells may temporarily store displaced ordinary records. No sentinel occurs inside an active partition. Process a range $`[l,h]`$ followed by two stoppers $`p,q`$ with $`\max A[l..h] < p\le q`$. After a stable split at position $`i`$, interchange cells $`i+1`$ and $`h+1`$ and process the left child $`[l,i-1]`$. Its stoppers are the pivot and $`p`$. On completion of any range ending at $`u < n`$, its parent's pivot is at $`u+1`$ if it was a left child, and the saved $`p`$ at $`u+2`$. Scan from $`u+3`$ for the first entry at least $`p`$. This is $`q`$ at some position $`v`$, since the intervening keys are all below $`p`$. Swap $`u+2`$ and $`v-1`$ to restore the right child and old stopper, then process $`[u+2,v-2]`$. An empty right child makes that swap a no-op. An empty left child also returns immediately using its end index. A completed right child has the same end index as its parent, so consecutive right-child returns require no stack and the next pending left-child return is handled by the same rule. Completion at $`u=n`$ ends the algorithm.

If the right child is nonempty, the initial interchange stores its first record in cell $`h+1`$. The saved $`p`$ is then at $`i+1=u+2`$ and $`q`$ at $`h+2=v`$. On returning from the left, the scan passes the remaining right records and the displaced first record, all strictly below $`p`$. The restoring swap exactly undoes the initial interchange. Both children thus return with their own stoppers restored. Every extra scan costs at most the parent size plus a constant. Pending right children regain exactly their original stable order before any test or pivot choice. This gives constant auxiliary words and the same asymptotic random-pivot bounds. The ordinary in-place **stable** selection guarantee preserves ties and by itself does not ensure restoration of all relative orders, so this argument makes no claim for a deterministic exact-median implementation.

## 4. Shuffled subsequences and a different Quicksort implementation

**Literature update.** Write $`H_{\ast}`$ for the minimum entropy of lengths over partitions into arbitrary increasing or decreasing subsequences (SMS). Restricting to increasing subsequences gives SUS. [Levcopoulos and Petersson (1994)](https://doi.org/10.1006/inco.1994.1050) gave a bound in terms of the number of subsequences. [Barbay and Navarro (2013), §5](https://arxiv.org/pdf/1108.4408) distinguish the entropy of a computed minimum-cardinality cover from minimum entropy. Nine days after Sen's v3, [van der Hoog, Rotenberg and Rutschmann (11 October 2026), Lemma 8 and Theorem 25](https://arxiv.org/pdf/2610.15828) gave a positive answer to the general sorting question. Their Quicksort-based **SkeletonSort** takes expected $`O(n(1+H_{\ast}))`$ time on distinct keys without finding a cover. Their Theorem 2 also yields the entropy bound via a unified-bound dictionary. Their Appendix F asks for a simpler algorithm avoiding the stronger regularity measures. This does not establish the bound for Slabsort itself.

Sen's stopping test alone cannot achieve this guarantee. On even-sized input consisting of all odd keys followed by all even keys, two increasing subsequences suffice. Every interval of four or more ranks is neither increasing nor decreasing in input order. Even the two-direction test with median partitions thus takes $`\Theta(n\log n)`$ work. SkeletonSort instead keeps minima and maxima over subtrees of an index tree so a partition can skip entire subtrees.

### Proposed strengthening for SkeletonSort

For any fixed $`A>0`$, the same $`O_A(n(1+H_{\ast}))`$ time bound holds with failure probability at most $`n^{-A}`$. Here is a direct entropy argument using [their deterministic Lemma 22](https://arxiv.org/pdf/2610.15828#page=18). Pad to a power of two if necessary with one extra increasing subsequence of larger sentinels. This increases the entropy cost $`nH_{\ast}`$ by at most $`O(n)`$, using the original cover and the new part. Below, $`n`$ denotes the padded size, at most twice the original size. The extra sentinels here are distinct.

Their lemma bounds time by a constant times $`n`$ plus the sum, over each input position except the first, of distances to an arbitrary earlier position in two trees. The first tree is a complete binary tree on positions. The second is the random Quicksort pivot tree on ranks, padded so that distance between two keys equals twice the height of their lowest common ancestor in the original pivot tree. Heights count edges. Choose each position's predecessor in its monotone part, linking each initial position other than 1 to position 1.

In either original tree let $`N_h`$ count nodes of height at least $`h`$. In the complete tree $`N_h\le 2n/2^h`$. We show below that with the required probability, simultaneously for all integers $`h\ge1`$, in the pivot tree

```math
N_h\le C_A n e^{-c_A h}.
```

For a monotone part of size $`t`$, consecutive members appear in order or reverse order in each tree. At most two consecutive pairs have any one node as lowest common ancestor, since they cross between its left subtree, own key if present, and right subtree. Hence the distance sum within this part in either tree is at most $`2\sum_{h\ge1}\min(t,2N_h)=O_A(t(1+\log(n/t)))`$ by splitting at height $`O_A(1+\log(n/t))`$. The extra initial link costs $`O_A(\log n)`$, absorbed by the same bound. Summing proves the claim for every cover on the same event.

**Height count proof.** Assign independent continuous priorities to the ranks, making each interval's maximum priority its pivot. A random pivot tree on $`m`$ keys has probability at most $`C m^5 e^{-h}`$ of height at least $`h`$. Indeed the depth of a fixed key is bounded by the sum of record-maximum counts scanning away from it on either side. Exclude the key itself from both scans so the two sets of priorities are disjoint. These counts dominate the actual ancestor counts, since an ancestor has to be a record even with the key included. The two counts are independent and have independent record indicators of probabilities $`1/i`$ on each side. Their exponential moment at one is at most $`\exp(2(e-1)(1+\log m))`$. Apply Markov and sum over keys.

For $`1\le h\le 2\log n`$ set $`L=\lfloor e^{h/8}\rfloor`$. A rank with subtree height at least $`h`$ satisfies one of two local tests within radius $`L`$.

1. It exceeds all $`L`$ priorities immediately on one side, if that side has $`L`$ keys. This has probability at most $`2/(L+1)`$ and covers a subtree extending outside the window.
2. The pivot tree of the clipped window has height at least $`h`$. This covers a subtree contained in the window because restricting to a contiguous interval preserves ancestor relations among surviving keys. In fact a pair’s lowest common ancestor is the maximum-priority key on the ranks between them, inclusive. Its probability is at most $`C(2L+1)^5 e^{-h}=O(1/L)`$.

Group these union indicators by rank modulo $`2L+1`$. Within each group the windows are disjoint. A Chernoff bound gives at most $`C' n/L^2`$ successes per group except with probability $`\exp(-\Omega(n/L^2))`$ for a large absolute $`C'`$. Since $`L\le n^{1/4}`$, a union bound over groups and heights gives $`N_h=O(n e^{-h/8})`$ throughout this range with superpolynomial confidence. For larger heights use monotonicity, giving $`N_h=O(n^{3/4})`$, and the full-tree height bound above, which makes $`N_h=0`$ beyond $`(A+7)\log n`$ except with probability $`O(n^{-A-2})`$. Taking $`c_A=1/(4(A+7))`$ proves the simultaneous estimate for all sufficiently large $`n`$.

## Reproduction

Run [`python3 code/adaptive_check.py`](../code/adaptive_check.py) from the repository root to reproduce [the small-case checks](../results/adaptive-check.txt). For every permutation through size eight the script checks the counting inequalities by ordered type and compares the stopper traversal against the recursive trace under four pivot policies, including both extreme pivots. Python lists simulate the stable partition, so this test checks the traversal and restored order only. It does not measure the cited partition primitive's workspace.
