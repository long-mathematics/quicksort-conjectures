# Online multiway pivot classification with repeated keys

**Theorem.** Fix a sample size $`k`$, a number $`1\le d\le k`$ of pivots, and their $`d`$ order statistics in the sample. At each partition, sample $`k`$ records uniformly without replacement. Remove all records equal to any pivot value and recurse on the strict gaps as in the [fixed-tree multiset bound](equal-keys.md#a-bounded-family-of-multiway-schemes). With distinct pivot values, classify the records in uniform random order. Before each record, choose a binary search tree on the pivots minimizing the total comparison cost for the labels observed so far. The labels comprise the $`d+1`$ strict gaps and the $`d`$ equalities. A comparison with a pivot is three-way. Fixed bounded nonnegative pseudocounts and arbitrary tie breaking are allowed. Coincident pivots may use any $`O_k(m)`$ partition on a list of size $`m`$ that removes the pivot values. Lists below size $`k`$ use a bounded comparison sort.

Let $`D`$ be the $`d+1`$ continuous spacings from the designated order statistics of $`k`$ independent uniforms. For a tree $`T`$, write $`L_T(D)`$ for the sum of its external depths weighted by $`D`$, and put
```math
 \lambda=\frac{\mathbb E\min_T L_T(D)}{\mathbb E H(D)} .
```
For every fixed multiset of $`n`$ records with relative frequencies $`p`$, its expected comparison count satisfies
```math
 \mathbb E C=\lambda nH(p)+O_k(n).
```
Here the implicit constant also allows the fixed pseudocount bound and partition and cutoff cost constants. Every rule choosing the next tree from the observed history before seeing the next randomly ordered record has the lower bound $`\mathbb E C\ge\lambda nH(p)-O_k(n)`$ in the same model, with the same sampling and pivot removal. In particular, the leading coefficient is optimal in this class when $`H(p)\to\infty`$. Independent reshuffling after the pivot sample supplies the uniform scan order even for adversarially ordered input. The next record is hidden until the tree for it has been chosen.

Wild's question about multiway repeated-key algorithms encompasses several partition models. The following argument covers classifiers that change their tree after each record. For distinct keys and all sample records used as pivots, HIKLN minimize observed gap counts with pseudocount one and identify the continuous-spacing oracle. [Wild, §12](https://www.wild-inter.net/publications/wild-2018.pdf) · [HIKLN, §2 and Lemma 8](https://arxiv.org/pdf/2503.22334)

## Learning the tree within a fixed partition

Condition on the labeled size-$`m`$ multiset and its sample, assuming distinct pivot values. Scanning all records in fresh uniform order is convenient. Omitting the at most $`k`$ sampled records changes the label counts by $`O_k(1)`$ in total; the same proof works on the remaining population. Write $`N`$ for the scanned population size, $`q`$ for its $`2d+1`$ label proportions, $`h_T`$ for the vector of comparisons per label, and $`L^*(q)=\min_T h_T\cdot q`$. Each entry of $`h_T`$ is at most $`d`$. For $`N\le1`$ the comparison cost differs from $`N L^*(q)`$ by $`O_k(1)`$.

After $`1\le j<N`$ observations, let $`\widehat q_j`$ be their proportions and $`q'_j`$ the remaining proportions. The hypergeometric variance formula gives
```math
 \mathbb E\|\widehat q_j-q\|_1\le C_k j^{-1/2},\qquad
 \mathbb E\|q'_j-q\|_1\le C_k(N-j)^{-1/2}.
```
Indeed both an observed prefix and its complementary suffix are uniform samples of their respective sizes. If $`T_j`$ minimizes the empirical costs after bounded pseudocounts, comparing it with a minimizer at $`q`$ gives
```math
 0\le h_{T_j}\cdot q-L^*(q)
 \le 2d\|\widehat q_j-q\|_1+O_k(1/j).
```
The actual next conditional cost is $`h_{T_j}\cdot q'_j`$, within $`d\|q'_j-q\|_1`$ of $`h_{T_j}\cdot q`$. Summing shows that the expected partition classification cost is $`N L^*(q)+O_k(\sqrt m)`$. For an arbitrary history-dependent classifier the same last inequality gives the lower bound $`N L^*(q)-O_k(\sqrt m)`$, since $`h_{T_j}\cdot q\ge L^*(q)`$ for every tree. The first record always costs $`O_k(1)`$.

## Summing over the recursion

Couple the sample to continuous cuts by splitting the unit interval into $`m`$ equal cells in record-rank order and conditioning the $`k`$ sampled uniform points to lie in distinct cells. In this coupling write $`s`$ for the fraction of all records whose values equal at least one selected pivot. With distinct pivot values, the continuous and discrete gap labels agree off the pivot blocks. Therefore for every tree, the difference between its cost per record on the full discrete population and its external-depth cost at $`D`$ is at most $`d s`$. This bound survives taking minima. Dropping the at most $`k`$ sample records changes every unnormalized tree cost by at most $`kd`$. When pivot values coincide, use an $`O_k(m)`$ error on that event. Conditioning the continuous uniform points to occupy distinct cells changes the unconditional expectation of the bounded variable $`\min_T L_T(D)`$ by $`O_k(1/m)`$, by the collision union bound.

The [fixed-tree proof](equal-keys.md#a-bounded-family-of-multiway-schemes) bounds the total expected charges $`\sum m s`$ and $`\sum m\mathbf1_{\{\mathrm{coincident\ pivots}\}}`$ by $`O_k(n)`$. It also bounds the expected number of visits of each record to any dyadic size band by a constant depending only on $`k`$: three splits with all sampled ranks in the middle half force exit, each such split has probability at least $`4^{-k}`$ when $`m\ge8k`$, and smaller sizes add at most $`8k`$ visits. In particular,
```math
 \mathbb E\sum_{\rm partitions}\sqrt m
 =\sum_{\rm records}\mathbb E\sum_{\rm visits} m^{-1/2}
 \le C_k n\sum_{j\ge0}2^{-j/2}=O_k(n).
```
The same visit argument applies to bands $`[2^j,2^{j+1})`$ independently of record multiplicity. Accumulated sampling costs, cutoff costs and the $`O_k(1)`$ conditioning error per node also total $`O_k(n)`$.

Consequently the empirical policy costs $`\mathbb E[\min_T L_T(D)]\,\mathbb E\sum m+O_k(n)`$, and the corresponding one-sided bound holds for any policy in the stated class. The entropy telescoping identity and its pivot-block error estimate in the fixed-tree proof give $`\mathbb E[H(D)]\,\mathbb E\sum m=nH(p)+O_k(n)`$, completing the proof.

For two pivots from a uniform pair, the gaps are uniform on the triangle and $`\min_T L_T(D)=2-\max(D_0,D_2)`$. Conditional on $`D_0+D_2`$, the fraction in the first outer gap is uniform on $`[0,1]`$, giving $`\mathbb E\max(D_0,D_2)=(2/3)(3/4)=1/2`$. Each gap has density $`2(1-u)`$, so $`\mathbb E H(D)=5/6`$. The optimal leading coefficient for fixed multisets in this model is therefore $`9/5`$.
