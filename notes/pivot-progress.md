# Adaptive random positions and a specified 64-pivot counterexample

**Research draft, 8 December 2026.** These are two independent proposed results. The first concerns the order in which random numbers are read. The second fixes all the sorting routines in a counterexample that was previously existential in [the variants note](variants.md).

## 1. No fixed independence level suffices for one depth-first convention

[Knudsen and Stöckel, §6, pp. 11–12](https://arxiv.org/pdf/1502.05729#page=12) distinguish selecting a random position in each new subproblem from the two global schedules analyzed in their paper. An adaptive formulation needs to specify which random numbers are used at the calls. Consider this conventional implementation on distinct keys.

* Partition stably and visit the smaller-*rank* side first, regardless of its size. Complete that entire subtree before visiting the larger-rank side.
* Number the nonempty calls from time $`0`$ in this order. At a size-$`m`$ call use position $`1+\lfloor m U_t\rfloor`$. A singleton consumes one draw and performs no comparisons. The $`n`$ fractions are $`k`$-wise independent continuous uniforms.

For **every fixed positive integer** $`k`$ and every sufficiently large $`n`$, some such law forces expected comparisons

```math
\Omega_k(n^{1+1/(2k+4)}).
```

The sorted input suffices. More generally the law can be chosen for any given fixed input. In the other direction, for every fixed input and law the expected cost is at most

```math
O_k\!\left(\min\{n^2,n^{1+3/(k+1)}\}\right).
```

For sorted input the 3 can be replaced by 2. These bounds leave an exponent gap. The lower bound refutes a general guarantee for this implementation even with arbitrarily large **constant** independence. It does not assert a lower bound for a schedule that skips singleton draws, always selects the largest active list, or uses distinct random streams indexed by nodes. See [the global-schedule results](limited-independence.md) for the model distinction.

### A path that consumes most of its time elsewhere

Follow the rightmost path. At time $`t`$ on that path the remaining list contains ranks $`t+1,\ldots,n`$. If the pivot has global rank $`j`$, the next right-path time is exactly $`j`$, as the left subtree has $`j-t-1`$ records and takes that many draws. The sentinel $`j=n`$ ends the path. Under product randomness precompute independent $`J_t`$ uniform on $`\{t+1,\ldots,n\}`$ for $`0\le t < n`$. On the sorted input set

```math
U_t=\frac{J_t-t-1+V_t}{n-t},
```

with independent uniform jitters $`V_t`$ independent of the entire $`J`$ vector. For another fixed input use the zero-based position of rank $`J_t`$ in the stable restriction to the suffix of ranks instead of $`J_t-t-1`$. Either map converts $`k`$-wise independent discrete choices to $`k`$-wise independent continuous uniforms. It only has to implement the rank transition on the rightmost path. On all intervening calls the fractions are used normally.

Put $`L=\lfloor n^{1/(2k+4)}\rfloor`$. Starting immediately after $`B_0=\{0\}`$ put consecutive disjoint time blocks $`B_1,\ldots,B_{k+L}`$ of lengths $`\lfloor n/(4k)\rfloor`$ for the first $`k`$ and $`\lfloor n/(4L)\rfloor`$ for the last $`L`$. All lie in $`[0,n/2]`$. Choose one independent uniform $`\xi_i\in B_i`$ per block. Start from the product law and overwrite

```math
J_{\xi_i}=\xi_{i+1},\qquad 0\le i < k+L.
```

This planted law forces at least $`L`$ pivots on lists of size at least $`n/2`$. It does not itself have the right low-dimensional marginals. We will retain a constant positive fraction of this law in an exact $`k`$-wise construction.

### Correcting all marginals simultaneously

All expectations and norms below, unless subscripted, refer to the product law of $`J`$. Write $`\Pi`$ for the projection onto interactions involving at most $`k`$ coordinates. Explicitly, for a function $`f`$,

```math
\Pi f=\sum_{|S|\le k}\ \sum_{T\subseteq S}
 (-1)^{|S|-|T|}\mathbb E[f\mid J_T].
```

For independent coordinates this keeps the constant and products of centered one-coordinate functions with at most $`k`$ distinct factors, and kills longer products. This follows by expanding each conditional expectation on such products, which span the function space. In particular $`\Pi^2=\Pi`$ and $`\mathbb E[f-\Pi f\mid J_T]=0`$ for $`|T|\le k`$. Each atom on $`T`$ has probability at least $`n^{-k}`$, so the displayed sum gives

```math
\|\Pi f\|_\infty\le C_k n^{2k}\mathbb E|f|.
```

For $`v\in B_i`$, $`u\in B_{i+1}`$ set $`H(v,u)=(n-v)\mathbf 1_{\{J_v=u\}}-1`$. The planted density relative to product measure is

```math
P=\mathbb E_\xi\prod_{i=0}^{k+L-1}(1+H(\xi_i,\xi_{i+1})).
```

Consequently $`F=\Pi P`$ keeps precisely the expanded terms with at most $`k`$ selected edges, since the tails of the selected edges use distinct coordinates. Split any such edge set into maximal consecutive runs. Its averaged product factors over the runs because separated runs use disjoint sets of $`\xi`$ variables. For a run starting at $`i`$ of length $`\ell`$ the factor is

```math
A_{i,\ell}=\mathbb E_\xi\prod_{h=i}^{i+\ell-1}H(\xi_h,\xi_{h+1}).
```

Every absolute row average over $`u\in B_{h+1}`$ is at most $`1+n/|B_{h+1}|`$, since at most one entry receives the large indicator term. Successive averaging, starting at the end, bounds each root run by $`(1+8k)^k`$ and every run by $`(1+8L)^\ell`$ once $`L\ge k`$ and $`n`$ is large.

For $`i>0`$ condition on all coordinates in later blocks. Then $`A_{i,\ell}`$ is an average of $`|B_i|`$ independent centered row contributions, one for each starting vertex $`v\in B_i`$. The rest of each row is now fixed, and each contribution has absolute value at most $`(1+8L)^\ell`$ by the same row bound. Hoeffding's inequality gives

```math
\Pr(|A_{i,\ell}|>1/L)
\le 2\exp\left(-\frac{|B_i|}{2L^2(1+8L)^{2\ell}}\right)
\le 2\exp(-c_k n/L^{2k+3}).
```

Here $`|B_i|\ge n/(8L)`$. The bound survives averaging over the conditioning. Except on a set of probability $`O_k(L e^{-c_k L})`$, every nonroot run of length at most $`k`$ is therefore at most $`1/L`$ in absolute value. A selection with $`r`$ nonroot runs has $`O_k(L^r)`$ possible descriptions by the starting positions, lengths and an optional root run. Summing gives $`|F|\le C`$ there, with $`C\ge1`$ depending only on $`k`$. On the entire space $`|F|\le C_k n^{2k}`$ by the projection bound and $`\mathbb E P=1`$.

Set $`F_0=\min(F,C)`$ and $`R=\Pi(F-F_0)`$. The exceptional set and the projection bound imply $`\|R\|_\infty=o(1)`$. The density

```math
D=1+\frac{P-F_0-R}{2(C+1)}
```

satisfies $`\Pi D=1`$ exactly. It integrates to one and has the prescribed product marginals on every set of at most $`k`$ coordinates. Also $`D\ge P/(2(C+1))`$ for large $`n`$, since $`F_0\le C`$ and $`\|R\|_\infty\le1`$. This proves the lower bound. The correction is an existence construction and need not be efficient to sample.

### An upper bound from all possible contiguous rank intervals

Fix a dyadic size scale $`m\le |I| < 2m`$ and a threshold $`0 < \eta < 1/4`$. The nodes in this size range form disjoint chains, because two children of size at least $`m`$ cannot fit. The chain heads have disjoint rank sets, so there are at most $`n/m`$ chains. Along one chain call a transition cheap if it loses at most $`\eta m`$ records, including the pivot. Each chain has at most $`1/\eta`$ other transitions. Thus its number of nodes is $`O_k(1/\eta)`$ plus the number of starting nodes of runs of $`k`$ consecutive cheap transitions. Indeed each maximal cheap run contributes fewer than $`k`$ transitions beyond those counted starts.

For **each hypothetical starting state** consisting of a time and a rank interval at this scale, the next $`k`$ transitions along this chain are testable with at most $`k`$ different coordinates. Stability fixes every input list given its rank interval. To follow a left child advance time by one. To follow a right child advance by the size of the left child plus one. Stop at a failure or if the required next node or time is unavailable. The tests have exactly their independent probabilities because each new time depends only on already queried coordinates and the times increase strictly. This can also be seen by summing over the finitely many possible sequences of pivot positions. At each step at most $`2\lfloor\eta m\rfloor`$ pivot ranks allow a cheap transition. The probability of a successful test is at most $`(2\eta)^k`$, without conditioning on the state ever being reached.

There are at most $`n^2m`$ choices of a starting time, lower rank and size. Summing their success probabilities and charging at most $`2m`$ comparisons per node gives an expected cost at this scale of

```math
O_k(n/\eta+n^2m^2\eta^k).
```

Take $`\eta=(n m^2)^{-1/(k+1)}/8`$ and sum the geometric series over $`m`$. This proves the upper estimate. For sorted input the initial lower rank can be omitted, because every hypothetical list has its ranks in order, leaving only $`nm`$ states. Use $`\eta=(m^2)^{-1/(k+1)}/8`$ in that case. The trivial quadratic bound remains available throughout.

The same test also yields an $`O(n\log n)`$ upper bound for $`k\ge C\log n`$ with a sufficiently large absolute $`C`$. To see this without accumulating a factor $`k`$ per scale, fix any target rank and any hypothetical starting state containing it. Follow the target for $`k`$ pivots or until it is selected. At each live step at least half the ranks either select it or leave it in a child of size at most three quarters of the parent. Count all post-termination steps as successes. The independent test law and a binomial lower-tail bound give probability at most $`e^{-k/16}`$ for fewer than $`k/4`$ successes. When $`(3/4)^{k/4}n < 1`$ this bounds the probability of survival. For the root state alone a union bound over the $`n`$ targets suffices for the height estimate. Use only $`\lceil C\log n\rceil`$ draws in each path test and charge the exceptional event at most $`n^2`$ comparisons.

### A different threshold when always processing the largest list

On **sorted or reverse-sorted input**, with stable partition and a largest-remaining-list schedule, pairwise independence suffices for $`O(n\log n)`$ expected comparisons. One-wise uniformity fails. Here one may keep or skip singletons, since they cannot precede a larger active list.

For the upper bound write $`m_t`$ for the nonincreasing size sequence, this time indexed from 1. Put $`G_t=\mathbf 1_{\{1/4\le U_t < 3/4\}}`$. Whenever $`G_t=1`$ and $`m_t\ge2`$, both children have size at most $`3m_t/4`$. Tracing the ancestors of each record thus gives

```math
\sum_{t:\,m_t\ge2} m_t G_t=O(n\log n)
```

deterministically. Pad sizes by zeros if the nontrivial calls end early. For each block of indices $`[2j,4j)`$ with $`j`$ a power of two and $`2j\le n`$, consider the preceding block $`[j,2j)`$. If at least $`j/4`$ of its indicators are one, the current block's comparison cost is bounded by eight times the preceding sum of $`m_tG_t`$ over nontrivial calls. Indeed, if the current block has any comparisons then every preceding size is at least $`m_{2j}\ge2`$. Otherwise the bound is automatic. The event of fewer than $`j/4`$ successes has probability at most $`4/j`$ by pairwise independence and Chebyshev's inequality. Even charging $`2jn`$ on this event costs only $`O(n)`$ in expectation per block. Sum and include the root.

For the lower bound let every $`U_t`$ equal a common uniform $`u`$. Suppose $`n^{-1/2}\le u\le1/8`$. At nodes of size $`m\ge\sqrt n`$ the smaller child and pivot together occupy a fraction $`v\le u+1/m\le2u`$ of the keys. For a split into two children and the pivot singleton, the drop in the potential $`m\ln m`$ is $`m`$ times the entropy of the three proportions. That entropy is at most

```math
-v\ln v-(1-v)\ln(1-v)+v\ln 2=O(u\ln(1/u)).
```

The bound follows by first grouping the smaller child with the pivot. Stop each branch below size $`\sqrt n`$. The frontier potential is at most $`(n/2)\ln n`$, so telescoping requires at least $`c n\ln n/(u\ln(1/u))`$ comparisons, since $`m-1\ge m/2`$ at the charged nodes. Integrating in $`u`$ on the indicated range gives $`\Omega(n\log n\log\log n)`$. This argument is independent of the visit order. The upper bound relies on monotone input giving a fixed set of good fractions across all current lists. It does not resolve largest-first for arbitrary permutations.

## 2. Selection sort fails all three 64-pivot extensions

In [Holmgren, Ischebeck, Krenn, Lesny and Neininger, v2, §1.1 and after (2)](https://arxiv.org/pdf/2503.22334v2), take **straight selection sort for the pivots and for every terminal list**, always comparing every remaining candidate with the current minimum. Use the last 64 records as pivots, stable classification in input order, and minimize the predicted comparison cost at each step. For definiteness break ties by lexicographically first preorder sequence of pivot indices. In fact the estimates below work with any fixed rule for resolving those ties.

We show that for this implementation on a uniform permutation, on a common subsequence the mean after removing the first two terms has magnitude $`\Omega(n^\sigma)`$ and the variance after removing the leading term has magnitude $`\Omega(n^{2\sigma})`$, where $`0.772283 < \sigma < 0.772285`$. As explained below this contradicts both metric bounds at $`\varepsilon=1/25`$ as well as the proposed mean expansion.

### The relevant roots

Use $`K=64`$, $`\lambda=65!`$, $`P(s)=\prod_{j=0}^{63}(s+j)-\lambda`$. The [leaf-count calculation](variants.md) proves that the roots are simple, that 2 is the sole root with real part at least 2 and that one root $`s`$ is within $`10^{-6}`$ of $`1.772284+1.687235i`$. Write $`w=s-1=\sigma+i\tau`$.

Only $`2,s,\bar s`$ have real part at least $`3/2`$. Indeed the modulus of the product at $`3/2+2.7i`$ exceeds $`\lambda`$ by direct rational comparison of squares. Thus for a root $`x+iy`$ with $`x\ge3/2`$ and $`y>0`$ we need $`y < 2.7`$. The sum of arguments is positive and at most $`2.7\sum_{j=0}^{63}(j+3/2)^{-1} < 12`$, so must equal $`2\pi`$. On a level set of the product modulus, increasing $`y`$ requires strictly decreasing $`x`$ and hence strictly increases the sum of arguments. This gives uniqueness in the upper half-plane. The numerical inequalities here and below are checked by [a rational-arithmetic script](../code/pivot_progress_check.py).

### Partition costs and a monotone excess

Let $`D`$ be the vector of the 65 uniform spacings of the pivots. It has the Dirichlet law with all parameters one. Conditional on $`D`$, the gap labels of the remaining records are independent draws from $`D`$. Let $`l(q)`$ denote minimum average depth over classification trees at probabilities $`q`$, and write $`\gamma=\mathbb E l(D)`$. After $`j`$ labels the posterior mean is $`q_j=(\mathbf 1+C_j)/(65+j)`$ where $`C_j`$ counts the labels so far. Its conditional covariance is $`(\mathrm{diag}(q_j)-q_jq_j^{\mathsf T})/(66+j)`$ for the posterior random vector $`D`$, by the Dirichlet density. In particular

```math
\mathbb E\|D-q_j\|_1^2\le 65/(66+j).
```

The conditional expected cost of the next classification given the first $`j`$ labels is $`l(q_j)`$. The function $`l`$ is concave as a minimum of linear functions and 64-Lipschitz in the 1-norm. Since $`q_j`$ is a martingale of conditional means, the excess

```math
e_j=\mathbb E l(q_j)-\gamma
\quad\text{satisfies}\quad
0\le e_{j+1}\le e_j\le\min\{1,64\sqrt{65/(66+j)}\}.
```

For the constant bound, a tree with 63 leaves at depth 6 and two at depth 7 gives $`l(q_0)\le392/65`$. The binary entropy bound gives $`\gamma\ge(H_{65}-1)/\ln 2>392/65-1`$ by the uniform simplex integral, also used in the paper's Theorem 2.

Let $`Q_n`$ be the number of classifications' key comparisons, excluding pivot sorting. We also need

```math
\|Q_n-(n-64)l(D)\|_2=O(\sqrt n),\qquad n\ge64.
```

Indeed, conditional on $`D`$, subtract the conditional expected depth of the chosen tree given the earlier labels and $`D`$ from each actual depth. These bounded martingale differences sum to $`O(\sqrt n)`$ in second-mean norm. The conditional expected depth exceeds $`l(D)`$ by at most $`128\|q_j-D\|_1`$, by applying the Lipschitz bound to the chosen tree and the optimum separately. Sum the preceding second-mean bounds by the triangle inequality.

### An exact transfer formula for the mean

Let $`a_n`$ be the mean total cost. Set $`t_j=\binom j2`$ for $`j < 64`$ and

```math
t_j=2016+\gamma(j-64)+\sum_{h=0}^{j-65}e_h,\qquad j\ge64.
```

Thus $`t_{64}=2016`$ and we may regard size 64 as having 65 empty children. For larger nodes $`t_j`$ is the expected cost at the root. Write $`A(z)=\sum a_n z^n`$, $`T(z)=\sum t_n z^n`$. The same uniform composition recurrence as in [the leaf calculation](variants.md) gives

```math
(A-T)^{(64)}(z)=\lambda (1-z)^{-64} A(z).
```

The first 64 coefficients of $`A-T`$ vanish. In the variable $`u=-\ln(1-z)`$ this becomes $`P(d/du)(A-T)=\lambda T`$, with zero initial derivatives through order 63. Partial fractions for $`1/P`$ and integration of each first-order equation give

```math
A(z)=T(z)+\lambda\sum_{P(r)=0}\frac{F_r(z)}{P'(r)},
\qquad
F_r(z)=(1-z)^{-r}\int_0^z(1-v)^{r-1}T(v)\,dv.
```

For clarity, $`(1-z)F_r'=rF_r+T`$ with $`F_r(0)=0`$. Thus for any input sequence $`b_j`$ in place of $`t_j`$ the output coefficient is

```math
[z^n]F_r=\sum_{j=0}^{n-1}\frac{b_j}{j+1}\prod_{h=j+2}^n\frac{h-1+r}{h}.
```

Split the toll into the globally affine sequence $`2016+\gamma(j-64)`$ and a remainder $`b_j=O(\sqrt{j+1})`$. For the latter, when $`\mathrm{Re}\,r>3/2`$ the coefficient equals

```math
\frac{n^{r-1}}{\Gamma(r)}
\sum_{j\ge0} b_j\,\mathrm B(j+1,r) + O(\sqrt n).
```

Indeed the exact prefactor of the partial sum is $`\Gamma(n+r)/(\Gamma(n+1)\Gamma(r))`$. Use the gamma ratio estimate and $`\mathrm B(j+1,r)=O_r((j+1)^{-\mathrm{Re}\,r})`$ to bound the omitted tail. For $`\mathrm{Re}\,r < 3/2`$ the product in the finite formula is bounded by $`C_r(n/(j+1))^{\mathrm{Re}\,r-1}`$ by summing logarithms beyond a fixed initial segment. This gives $`O(\sqrt n)`$ even for negative integer roots.

The affine generating function is a linear combination of $`(1-z)^{-p}`$ for $`p=1,2`$. For each such term the output is $`((1-z)^{-r}-(1-z)^{-p})/(r-p)`$, interpreted as $`-(1-z)^{-p}\ln(1-z)`$ at $`r=p`$. Therefore for some real $`\alpha,\beta`$,

```math
a_n=\alpha n\ln n+\beta n+2\mathrm{Re}(b n^w)+O(\sqrt n),
\qquad b=\frac{\lambda M(s)}{P'(s)\Gamma(s)}.
```

Here $`\alpha,\beta`$ agree by uniqueness with the paper's Theorem 1. The quantity $`M(s)`$ is the continuation of $`\int_0^1(1-z)^{r-1}T(z)\,dz`$ to $`r=s`$ from $`\mathrm{Re}\,r>2`$. This just means using $`1/(r-p)`$ for each affine generating term and the absolutely convergent beta series for the remainder.

### Why the oscillatory coefficient cannot vanish

Before continuing, write the toll generating function as

```math
T(z)=\frac{z^2}{(1-z)^3}
 +(\gamma-64)\frac{z^{65}}{(1-z)^2}
 -\frac{z^{66}}{(1-z)^3}
 +\sum_{j\ge0} e_j\frac{z^{65+j}}{1-z}.
```

The first three terms simply replace selection sort beyond size 64 by the constant pivot cost plus the linear classification cost. Integrate the first and third terms together for $`\mathrm{Re}\,r>2`$ or start at $`\mathrm{Re}\,r>3`$ to integrate separately. Continuing the resulting beta identities gives

```math
M(s)=\mathrm B(3,s-3)+(\gamma-64)\mathrm B(66,s-2)
-\mathrm B(67,s-3)+\sum_{j\ge0}e_j\mathrm B(66+j,s-1).
```

The series converges locally absolutely for $`\mathrm{Re}\,s>3/2`$. Since $`P(s)=0`$, the beta product gives $`\mathrm B(66,s-2)=1/((s-2)(s-1))`$. Dividing by this nonzero factor yields

```math
\frac{M(s)}{\mathrm B(66,s-2)}
=\gamma-64-\frac{64}{s-3}
+\sum_{j\ge0} e_j(d_j-d_{j+1}),
\qquad
d_j=\frac{\mathrm B(66+j,s-2)}{\mathrm B(66,s-2)}.
```

The first three terms on the right have imaginary part greater than 24 by the certified disk. To bound the last sum, $`d_0=1`$ and

```math
|d_j|\le\prod_{h=66}^{65+j}\frac h{h-1/4}
\le (1+j/64)^{1/4}.
```

For the second inequality use $`\ln(h/(h-1/4))\le1/(4(h-1/4))`$ and compare with the integral of $`1/(4x)`$ over $`[h-2,h-1]`$. Partial summation bounds the error in modulus by

```math
e_0+\sum_{j\ge1}(e_{j-1}-e_j)(1+j/64)^{1/4}.
```

The boundary term vanishes since $`e_j=O(j^{-1/2})`$. Regard the nonnegative differences as masses at $`1+j/64`$. They have total mass $`e_0\le1`$ and mass strictly above $`x\ge1`$ equal to $`e_{\lfloor64(x-1)\rfloor}\le\min(1,65/\sqrt x)`$. Integrating the tail, the sum after $`e_0`$ is at most

```math
1+\frac14\int_1^\infty x^{-3/4}\min(1,65/\sqrt x)\,dx=2\sqrt{65}.
```

In particular the whole error is less than 18, proving $`b\ne0`$ for the specified implementation.

### Variance transfer and the metric rates

Write $`I_i`$ for the 65 gap counts, $`v_n`$ for the total cost variance, and define

```math
g=l(D)+\alpha\sum_i D_i\ln D_i,\qquad
W=\sum_i D_i^w-1,\qquad
m(p)=\mathbb E\sum_i D_i^p.
```

These are bounded random variables for $`g,W`$, using continuous extensions at zero. For $`\mathrm{Re}\,p>0`$ the simplex integral gives $`m(p)=65!\,\Gamma(1+p)/\Gamma(65+p)`$, so $`m(w)=1`$. Also $`\mathbb E g=0`$ by Theorem 1. Conditional on the root pivots and gap labels, the child permutations are independent uniform, and the partition cost is determined. Hence

```math
v_n=\mathbb E\sum_i v_{I_i}+\mathbb E B_n^2,\qquad
B_n=2016+Q_n+\sum_i a_{I_i}-a_n.
```

The mean formula and the partition estimate imply

```math
B_n=n g+b n^w W+\bar b n^{\bar w}\bar W+O_{L^2}(\sqrt n\ln n).
```

To check the replacements, $`\|I_i/n-D_i\|_2=O(n^{-1/2})`$ by the conditional binomial law. For $`x\ln x`$ truncate the derivative below $`1/n`$ by linear interpolation there. This costs $`O(1/n)`$ uniformly and gives Lipschitz constant $`O(\ln n)`$. The missing 64 records contribute only $`O(\ln n)`$ to the logarithmic terms. The function $`x^w`$ is Hölder of order $`\sigma`$ by integration of $`|w|x^{\sigma-1}`$. Its scaled replacement error is $`O_{L^2}(n^{\sigma/2})`$. All these estimates are uniform in the fixed number of children.

Squaring, the error is $`O(n^{3/2}\ln n)=o(n^{2\sigma})`$. In any power with $`1 < \mathrm{Re}\,p\le 2`$ the child recurrence replaces $`n^p`$ by $`m(p)n^p+O(n^{\mathrm{Re}\,p-1/2})`$ by Lipschitz continuity of $`x^p`$. Thus

```math
v_n=V n^2+2\mathrm{Re}(c n^{1+w})+
h n^{2\sigma}+2\mathrm{Re}(d n^{2w})+o(n^{2\sigma}),
```

where

```math
\begin{aligned}
V&=\frac{\mathbb E g^2}{1-m(2)},&
c&=\frac{2b\,\mathbb E[gW]}{1-m(1+w)},\\[3pt]
h&=\frac{2|b|^2\mathbb E|W|^2}{1-m(2\sigma)},&
d&=\frac{b^2\mathbb E[W^2]}{1-m(2w)}.
\end{aligned}
```

Indeed subtract the displayed powers with these coefficients in the variance recurrence. The remaining sequence $`r_n`$ satisfies $`r_n=\mathbb E\sum_i r_{I_i}+o(n^{2\sigma})`$. Every denominator is nonzero since $`|m(p)|\le m(\mathrm{Re}\,p) < 1`$ here. For large $`n`$ the sum of expected child weights $`\mathbb E\sum_i(I_i/n)^{2\sigma}`$ is bounded by some $`q < 1`$. Induction first gives bounded $`|r_n|/n^{2\sigma}`$ for $`n\ge1`$ using the bounded normalized toll and $`r_0=0`$. Its limsup is at most $`q`$ times itself by separating off finitely many small child sizes, proving the stated remainder. The leading $`V`$ agrees with the variance of the limit law $`Z_{64}`$ by the paper's Theorem 3.

Crucially $`h>0`$. At the midpoint of a simplex edge the sum defining $`W+1`$ has modulus $`2^{1-\sigma}>1`$. Continuity and full support give $`\mathbb E|W|^2>0`$. If $`c\ne0`$ choose a phase $`\theta`$ for which both $`\mathrm{Re}(c e^{i\theta})`$ and $`\mathrm{Re}(b e^{i\theta})`$ are nonzero. If $`c=0`$ take a phase at which $`h+2\mathrm{Re}(d e^{2i\theta})`$ and $`\mathrm{Re}(b e^{i\theta})`$ are nonzero. This is possible since the first function has positive average and the second has only isolated zeros. Along $`n=\lfloor \exp((2\pi j+\theta)/\tau)\rfloor`$ the phase $`n^{i\tau}`$ tends to $`e^{i\theta}`$. Thus both absolute errors have the lower bounds asserted at the start of §2.

Finally put $`Y_n=(X_n-a_n)/n`$ for the total count $`X_n`$. The uniform exponential moment bound from Theorem 4 permits the same truncation of the square at $`(4\ln n)^2`$ as in [the metric argument](variants.md). On the common subsequence,

```math
d_{\mathrm{KS}}(Y_n,Z_{64})=\Omega(n^{2\sigma-2}/\ln^2 n),
\qquad
W_p(Y_n,Z_{64})\ge W_1(Y_n,Z_{64})=\Omega(n^{2\sigma-2}/\ln n).
```

Since $`2\sigma-2>-0.455434`$, both bounds contradict $`O(n^{-1/2+1/25})`$. This yields a specific counterexample without deciding whether the larger cross term $`c`$ vanishes, and without asserting sharp rates.

## Checks and search scope

Run [the standard-library check](../code/pivot_progress_check.py) with assertions enabled and compare [the saved output](../results/pivot-progress.txt). It checks finite projections and path indexing, the numerical isolations and coefficient identities. It cannot verify the asymptotic arguments. A targeted search on adaptive pivot positions, limited independence, Knudsen–Stöckel, and optimal multi-pivot Quicksort rates located the two source papers linked above. I did not locate a later resolution of these specific formulations. This is a provisional search finding.
