# Almost-sure convergence and the fair-bit residual

**Proof draft, 8 December 2026.** The two proposed results below concern the same natural coupling as the [symbol note](symbols.md). They have not been independently refereed. The first is sharp within a family of sufficient tests. It is not a characterization of individual sources. The second gives the fluctuation scale, variance constant and limiting law for independent fair bits at fixed sample size. A corollary treats Poisson arrivals. See the [exact finite checks](#verification-and-limits) for the tree and record calculations.

Keys are i.i.d. infinite words on a finite ordered alphabet, and the pivot is the earliest key in its subproblem. Write $`S_n`$ for symbol cost and $`S(t)=S_{N(t)}`$ for an independent rate-one Poisson clock. At prefix level $`k`$ let $`p_w`$ be prefix probabilities, $`q_k=\sum_{|w|=k}p_w^2`$ and $`Z_k=\sum_{|w|=k}p_w T_w`$, with $`T_w`$ the ordinary centered key-comparison limit on that subsequence. Under $`\sum_k\sqrt{q_k} < \infty`$, [Fill, Theorem 3.1 and its proof](https://arxiv.org/pdf/1202.2601#page=10) give the Poissonized $`L^2`$ limit $`Y=\sum_k Z_k`$. All logarithms without a subscript are natural.

## 1. An iterated-logarithm test

Define $`L(q)=\sqrt{\log(e+\log(1/q))}`$ for $`0 < q\le1`$.

**Proposed theorem A.** If

```math
\sum_{k\ge0}\sqrt{q_k}\,L(q_k) < \infty,
```

then both $`(S(t)-\mathbb E S(t))/t`$ and $`(S_n-\mathbb E S_n)/n`$ converge almost surely to $`Y`$. For **every** finite nonnegative function $`W`$ with $`W(q)=o(L(q))`$ as $`q\downarrow0`$, there is a continuous binary source with independent, nonstationary symbols for which

```math
\sum_k\sqrt{q_k}\,(1+W(q_k)) < \infty
```

but both normalized centered costs have infinite limsup almost surely. The example can depend on $`W`$.

This addresses [Fill, Remark 3.2(f)](https://arxiv.org/pdf/1202.2601#page=11). The sufficient test strictly extends power summability. For example, after fair bit number $`j^2`$ insert $`\lfloor 2^{j^2/2}/j^2\rfloor`$ fixed zeros. Their contribution to the new test is $`O(\sqrt{\log(j+1)}/j^2)`$, whereas the contribution to $`\sum_k q_k^\alpha`$ does not tend to zero for any $`\alpha < 1/2`$.

### A maximal bound at one level

Suppress $`k`$ and write $`q=q_k`$, $`S_k(t)=\sum_w K_w(t)`$, where $`K_w(t)`$ counts key comparisons in the prefix stream of rate $`p_w`$. Omit zero masses. For a process $`A`$ write $`\bar A=A-\mathbb E A`$. We claim

```math
\mathbb E\sup_{t\ge1}\left|\bar S_k(t)/t-Z_k\right|
\le C\sqrt q\,L(q). \tag{1}
```

Consider dyadic windows $`[r,2r]`$ with $`r=2^j`$, $`j\ge0`$. For $`r < q^{-1/2}`$ use monotonicity and the all-pairs bound to get $`\mathbb E\sup|\bar S_k(t)/t|\le C r q`$. These bounds sum to $`O(\sqrt q)`$, and $`Z_k`$ is paid for only once. For $`r>1/q`$ the one-level maximal estimate in [§1 of the symbol note](symbols.md) with $`\alpha=1/4`$ gives $`C r^{-1/4}q^{1/4}`$ in $`L^2`$, summing to $`O(\sqrt q)`$. This estimate at one level requires no summability over levels.

In the middle windows call $`w`$ frequent if $`rp_w>1`$ and sparse otherwise. Use the same maximal estimate on the frequent subset, retaining the sum of powers of the masses before its final concavity bound. It gives

```math
\mathbb E\sup_{r\le t\le2r}
\left|\sum_{rp_w>1}\left(\bar K_w(t)/t-p_wT_w\right)\right|^2
\le C\sum_{rp_w>1}p_w^2(rp_w)^{-1/2}.
```

Indeed both the martingale and integrated drift estimates there use $`\sum p_w^{1+2\alpha}`$ before taking square roots. Summing over the dyadic windows gives $`O(q)`$ by a geometric series for each prefix. This bounds the second moment of the maximum. For the sparse limit terms $`\sum_{rp_w\le1}p_wT_w`$, sort prefixes by increasing probability. Doob's inequality for the partial sums of independent mean-zero variables gives the same $`O(q)`$ bound for the squared maximum.

Split each sparse count as $`K_w(t)=I_w(t)+A_w(t)`$, where $`I_w`$ indicates that the second arrival has occurred. The nonnegative increasing process $`A_w`$ vanishes through the second arrival. Since $`2rp_w\le2`$, the pair bound and the Poisson series give $`\mathbb E A_w(2r)^2\le C(rp_w)^3`$. For independent nonnegative increasing processes on $`[0,b]`$,

```math
\mathbb E\sup_{t\le b}\left|\sum_w\bar A_w(t)\right|^2
\le16\sum_w\mathbb E A_w(b)^2. \tag{2}
```

To see this, introduce independent copies, apply Jensen's inequality, and swap each copy pair by an independent fair sign. The triangle inequality reduces the norm to at most twice that for $`\sum_w\epsilon_w A_w(t)`$. Conditional on the paths replace each $`A_w(t)`$ by $`A_w(b)\mathbf 1\{U_w A_w(b)\le A_w(t)\}`$ using independent uniform variables $`U_w`$. Its conditional expectation is the original path, so Jensen bounds the expected squared supremum by its randomized counterpart. In order of activation the signed sums are partial sums with fixed weights. Doob's inequality proves (2). Zero endpoints contribute nothing. The applications here have finitely many jumps on each bounded interval.

After division by $`r^2`$, (2) costs $`C\sum_{rp_w\le1}p_w^2(rp_w)`$ per window. Summing once more gives $`O(q)`$. Only the centered second-arrival indicators remain.

### The cost of maximizing the second-arrival counts

Put $`a=r\sqrt q\ge1`$. For every real $`p\ge2`$,

```math
\left\|\sup_{t\le2r}\left|\sum_{rp_w\le1}\bar I_w(t)\right|\right\|_p
\le C\sqrt p\,(a+\sqrt p). \tag{3}
```

Indeed, symmetrize as above and condition on all arrival times. The signed process is a simple random walk observed for up to $`H`$ steps, where $`H`$ is the number of active indicators at $`2r`$. The walk maximum has conditional $`L^p`$ norm at most $`C\sqrt{pH}`$ by Doob's inequality and the terminal sub-Gaussian bound from $`\cosh u\le e^{u^2/2}`$. Here $`H`$ is a sum of independent Bernoulli variables with mean at most $`2a^2`$. Since $`\mathbb E e^H\le\exp((e-1)\mathbb E H)`$, integrating the exponential tail above $`(e-1)\mathbb E H`$ gives $`\|H\|_{p/2}\le C(a^2+p)`$. This proves (3).

If there are $`J`$ middle windows, choose $`p=2+\log(1+J)`$. In those with $`a\ge\sqrt p`$, (3) divided by $`r`$ is at most $`C\sqrt{pq}`$, and passing to the maximum costs at most $`J^{1/p}\le e`$. In the others use (3) at exponent two. Each normalized second moment is $`O(q)`$ and there are at most $`1+\log_2\sqrt p`$ such windows. This also costs $`O(\sqrt{pq})`$ in expected maximum. Since $`J\le C(1+\log(1/q))`$, this proves (1).

### Summation and fixed sizes

The one-level estimate of the [symbol note](symbols.md) implies convergence at each fixed level almost surely. Under theorem A, (1) gives an almost surely summable dominating sequence, so convergence passes through the level sum. For fixed sizes let $`f(n)=\mathbb E S_n`$. The increment argument there applied separately with $`\alpha=1/4`$ and $`\alpha=1/2`$ bounds the increment at level $`k`$ by

```math
C\min\{n^{1/4}q_k^{1/4},\sqrt{n q_k}\}.
```

For $`q_k\ge n^{-1/2}`$ the first term is at most $`n^{3/8}\sqrt{q_k}`$ before the constant. For smaller $`q_k`$ use the second term and the vanishing tail of the weighted series. Consequently

```math
f(n+1)-f(n)=o\left(\frac{\sqrt n}{\sqrt{\log\log n}}\right).
```

For $`t\to\infty`$ the crude upper bound $`C\sqrt n`$ on increments and the Poisson exponential tail outside $`[t/2,2t]`$ make that range negligible in $`\mathbb E|f(N(t))-f(\lfloor t\rfloor)|`$. Inside use the improved bound and $`\mathbb E|N(t)-t|\le\sqrt t`$ to get $`o(t)`$. The arrival times satisfy $`\tau_n=n+O(\sqrt{n\log\log n})`$ almost surely, so the improved bound gives $`f(\lfloor\tau_n\rfloor)-f(n)=o(n)`$ as well. Evaluation of the deterministic Poissonized mean at $`\tau_n`$ now transfers the limit to fixed sizes.

### Why the weight cannot be reduced uniformly

We strengthen the finite-grid argument in the [endpoint example](endpoint.md). Let $`M=2^\ell`$ and $`B_M(t)`$ count the level cost for $`M`$ equally likely fair-bit bins. Write $`B_M^{\mathrm d}(n)`$ for its fixed-size version. There is an absolute $`c>0`$ such that, with probability tending to one, both models have an observation on the following grid at which their centered level cost divided by time or sample size exceeds $`c L(1/M)/\sqrt M`$.

Take $`A=256`$, $`J=\lfloor(\log_A M)/5\rfloor-1`$, $`s_i=A^i`$ and $`t_i=\sqrt{2M s_i}`$ for $`\lceil J/2\rceil\le i\le J`$. Round down for discrete observations. The largest time $`b`$ is at most $`M^{3/5}`$.

* Through $`b`$ the expected number of same-bin triples is $`b^3/(6M^2)=o(1)`$. The second arrivals are independent one-point processes by bin. A bin contributes with probability $`p\le b^2/(2M^2)`$. Replace its Bernoulli count by a Poisson count with the same mean, drawing locations with the same conditional density. The failure probability over all bins is $`O(Mp^2)=o(1)`$ by comparing the probabilities of zero, one and more than one. The resulting Poisson intensity is $`(t/M)e^{-t/M}`$. Adding the missing intensity to get $`t/M`$ costs $`O(b^3/M^2)=o(1)`$ in probability. Thus the whole process agrees with a unit-rate Poisson process $`P(t^2/(2M))`$ through $`b`$ with probability tending to one under a coupling. Independently of this coupling, the pair and triple bounds give $`|\mathbb E B_M(t)-t^2/(2M)|\le Cb^3/M^2`$.
* On the grid, the Poisson and discrete sample sizes differ by at most $`1+\sqrt{t_i}\log M`$ simultaneously with probability tending to one by Chebyshev and a union bound. A matching pair involving one of the extra indices has probability at most $`C b^{3/2}(\log M)^2/M=o(1)`$ over the whole grid. The costs therefore agree there with high probability. The discrete mean differs from $`s_i`$ by $`O(b/M+b^3/M^2)=o(1)`$ uniformly.
* For each $`i`$ the previous deficit $`s_{i-1}-P(s_{i-1})`$ is at most $`\sqrt{s_i\log J}/4`$ except with probability at most $`J^{-A/32}`$ by the Poisson Chernoff bound. Meanwhile the independent increments $`P(s_i)-P(s_{i-1})`$ exceed their means by $`\sqrt{s_i\log J}/2`$ with probability at least $`J^{-1/3}`$ each for large $`J`$. Indeed they are sums of $`s_i-s_{i-1}`$ independent Poisson(1) variables. The Berry–Esseen error is exponentially small in $`J`$ and the normal upper tail at $`\sqrt{\log J}/(2\sqrt{1-1/A})`$ is of order $`J^{-1/[8(1-1/A)]}/\sqrt{\log J}`$. Hence with probability tending to one some centered value exceeds $`\sqrt{s_i\log J}/4`$. As $`\sqrt{\log J}\sim L(1/M)`$, either normalization works, for example with $`c=1/10`$.

Now choose successive fair-bit levels $`\ell_j`$ and insert

```math
d_j=\left\lceil\frac{3j\sqrt{M_j}}{c L(1/M_j)}\right\rceil,
\qquad M_j=2^{\ell_j},
```

fixed zeros after each chosen bit. Because $`(1+W)/L\to0`$, choose the level large enough that $`d_j(1+W(1/M_j))/\sqrt{M_j}\le2^{-j}`$. Ordinary fair levels already have a finite weighted sum. Make the grid failure probability at most $`2^{-j}`$ and impose the preceding-cost and separation requirements of the [endpoint construction](endpoint.md). The later-block requirement there is $`T d_j/(2M_j)\le2^{-j}`$ for the largest earlier observation $`T`$, which is possible by increasing $`M_j`$. These are unconditional choices. The previous limits remain bounded almost surely since $`\sum_j d_j/\sqrt{M_j} < \infty`$. At the chosen observations the current block contributes at least $`3j`$ and the later blocks together at least $`-2^{-j}`$. The first Borel–Cantelli lemma proves both infinite limsups. $`\square`$

## 2. The fixed-size fair-bit residual

[Bindjeme and Fill, Theorem 1.4](https://arxiv.org/pdf/1201.6445#page=3) evaluate the mean-square residual for key comparisons. [Neininger, Theorem 1.1](https://arxiv.org/pdf/1207.4556#page=3) proves its central limit theorem. [Fill and Matterer (2025), Theorem 5.1](https://doi.org/10.1017/S0963548325100102) treat a general comparison cost for QuickVal, which follows a single search path. The result below concerns the sum over the whole Quicksort tree. The literature search located no matching symbol-cost residual theorem for this model.

**Proposed theorem B.** For independent fair bits, put

```math
R_n=S_n-\mathbb E S_n-nY,\qquad c_*=\frac{2}{3(\log 2)^2}.
```

Then

```math
\mathbb E R_n^2\sim c_* n(\log n)^3,\qquad
\frac{R_n}{\sqrt{c_* n(\log n)^3}}\ \Longrightarrow\ \mathcal N(0,1).
```

Thus the variance of the residual on Fill's normalized scale is asymptotic to $`c_*(\log n)^3/n`$. The factor $`1/3`$ reflects the overlap of comparisons across prefix levels. Treating the levels as independent would miss an entire factor of order $`\log n`$ in the variance.

### Step 1. Bounds for a single level

Regard keys $`U_i`$ as independent uniform points in $`[0,1]`$. Level $`k`$ consists of $`M=2^k`$ equal bins. Let $`C_{n,k}`$ be the sum of key-comparison counts within the bins and put $`R_{n,k}=C_{n,k}-\mathbb E C_{n,k}-nZ_k`$. With $`\kappa_m=2(m+1)H_m-4m`$ the mean key cost, the key-comparison residual estimate implies

```math
\mathbb E(K_m-\kappa_m-mT)^2\le C m\log(2+m). \tag{4}
```

Indeed the published denominator is $`m+1`$, so replacing it by $`m`$ in the unnormalized residual just adds $`T`$ for $`m\ge1`$. The case $`m=0`$ is zero. We will use the uniform bounds

```math
\|R_{n,k}\|_2\le
\begin{cases}
 C\sqrt{n\log(2+n/M)},& M\le n,\\[3pt]
 Cn/\sqrt M,& M>n .
\end{cases} \tag{5}
```

For the first, condition on the bin counts $`N_b`$. The infinite relative sequences of values inside the bins can be generated independently of the sequence of bin labels. In each bin use (4) and the correction $`(N_b-n/M)T_b`$. The centered errors are conditionally independent, and their expected conditional variances sum to at most $`Cn\log(2+n/M)`$. Here and below, for a binomial variable $`N`$ of mean $`\mu`$, size biasing and Jensen give $`\mathbb E[N\log(2+N)]\le C\mu\log(2+\mu)`$.

It remains to bound the variance of $`\sum_b\kappa_{N_b}`$. Resampling a label changes this sum by the difference of two increments $`b_j=\kappa_{j+1}-\kappa_j=2H_{j+1}-2`$, evaluated on counts excluding that label. Each count marginally has law $`\mathrm{Bin}(n-1,1/M)`$. The increments have uniformly bounded variance under any binomial law. For mean $`\mu\ge2`$ compare to $`b_{\lfloor\mu\rfloor}`$ above $`\mu/2`$ using successive differences $`2/(j+2)`$ and use the exponential tail below $`\mu/2`$. Bounded means follow from the second moment of the count. Efron–Stein therefore gives $`O(n)`$.

For $`M>n`$, the conditional comparison variances sum in expectation to $`O(n^2/M)`$ by $`K_m\le\binom m2`$ and the binomial factorial moments of orders two through four. The same resampling argument gives $`O(n^2/M)`$ for the variance of the conditional mean since $`b_0=0`$ and $`\mathbb E b_N^2\le C n/M`$ for these counts. Finally $`\|nZ_k\|_2=n\sigma/\sqrt M`$ with $`\sigma^2=\mathrm{Var}(T)`$. This proves (5).

### Step 2. Freeze a smaller initial tree

For large $`n`$ set

```math
r=\left\lfloor n/\sqrt{\log n}\right\rfloor,\qquad
m=n-r,\qquad K=\lfloor\log_2 r\rfloor.
```

The first $`r`$ points build the initial trees. At level $`k\le K`$ write $`D_k(x)`$ for the depth of insertion of a new key $`x`$ into its initial bin tree. Define $`D(x)=\sum_{k=0}^K D_k(x)`$ and $`\langle D\rangle=\int_0^1D(x)\,dx`$. We will show

```math
\left\|R_n-\sum_{i=r+1}^n (D(U_i)-\langle D\rangle)\right\|_2
=o\left(\sqrt{n(\log n)^3}\right). \tag{6}
```

For one fixed level, the initial points and bin boundaries leave open gaps $`g`$ of lengths $`\ell_g`$. The next $`m`$ keys have gap counts $`N_g`$. The future relative sequences in each gap define ordinary limits $`T_g`$ and key costs $`K_{g,N_g}`$. Two exact identities are

```math
\begin{aligned}
C_{n,k}-C_{r,k}&=\sum_{i=r+1}^n D_k(U_i)+\sum_g K_{g,N_g},\\[3pt]
Z_k&=\langle D_k\rangle+2\sum_g\ell_g\log(M\ell_g)+\sum_g\ell_g T_g .
\end{aligned} \tag{7}
```

The first partitions comparisons by the time of the earlier key. For the second, expand the pathwise limit recursion in the [symbol note](symbols.md) at all initial pivots. Every pivot contributes its cell length to the integrated depth. Its logarithmic terms are twice the difference between the child and parent sums of length times log length. Telescoping from the original bins of length $`1/M`$ gives (7). Equivalently the expansion starts with empty trees and splits a gap at each insertion. Conditional on the initial points, independent future relative sequences can be used in the gaps, independently of their labels.

Subtract $`mZ_k`$ from the first identity and center unconditionally. Apart from the centered depth sum in (6), the difference $`R_{n,k}-R_{r,k}`$ is the centered version of

```math
\sum_g (K_{g,N_g}-m\ell_g T_g)-2m\sum_g\ell_g\log(M\ell_g). \tag{8}
```

We bound its variance by

```math
C\left(m+\frac{m^2}{r}\right)\log^2(2+m/r). \tag{9}
```

Here are details controlling both sources of randomness. A gap containing an independent uniform query has length $`Q`$. With either $`r`$ or $`r-1`$ initial keys, $`\Pr(Q>u)\le2e^{-(r-1)u/2}`$ for $`0 < u\le1`$, since on one side a segment of length $`u/2`$ must be empty and inside the bin. Thus $`\mathbb E(rQ)^a\le C_a`$ for each fixed $`a>0`$.

* Given the initial points and gap counts, center each key cost by $`\kappa_{N_g}`$. As in (5), (4) and the count correction give a total expected conditional variance at most $`C m\,\mathbb E\sum_g\ell_g\log(2+m\ell_g)=O(m\log(2+m/r))`$. The bound follows by size biasing the gaps with the query.
* Given the initial points, the conditional mean over relative sequences still varies through $`\sum_g\kappa_{N_g}`$. Resampling one future label now involves two possibly different binomial means. Bound the squared difference by twice the sum of squared increments. For binomial mean $`\mu`$, $`\mathbb E b_N^2\le C\log^2(2+\mu)`$ by the bounded variance above and Jensen's inequality for the first moment. Each selected gap has the query distribution. Since $`\log(2+m Q)\le\log(2+m/r)+rQ`$, Efron–Stein costs $`O(m\log^2(2+m/r))`$ after averaging.
* The remaining conditional mean of (8) is a sum over gaps of $`F(\ell)=\mathbb E\kappa_{\mathrm{Bin}(m,\ell)}-2m\ell\log(M\ell)`$. Splitting a gap of size $`q`$ in two changes this sum by at most $`C m q\log(2+m q)`$. For the first part use the size-biased bound on each term. The logarithmic change is at most $`2m q\log2`$ by binary entropy, with the $`\log M`$ terms canceling. Resampling one initial key amounts to comparing two splits after deleting that key. Each split gap has the query law for $`r-1`$ initial points. Thus Efron–Stein costs $`O(r\,\mathbb E[(mQ)^2\log^2(2+mQ)])=O((m^2/r)\log^2(2+m/r))`$.

This proves (9), uniformly in the level. Its square root is $`O(\sqrt n(\log n)^{1/4}\log\log n)=o(\sqrt{n\log n})`$. By (5) the same asymptotic bound holds for each initial $`\|R_{r,k}\|_2`$. Sum over $`k\le K`$ by the triangle inequality. For $`r < 2^k\le n`$ there are only $`O(\log\log n)`$ further levels with norms $`O(\sqrt{n\log n})`$. The remaining tail sums to $`O(\sqrt n)`$ by (5). This proves (6) with no independence assumption between levels.

### Step 3. The record representation for one query

Put $`b=\log r`$. Condition on the unordered initial sample and an independent uniform query $`x`$. The arrival order is a uniform permutation. On each side of $`x`$ list the sample points by increasing distance from it. Write $`N_{k,\pm}(x)`$ for the list lengths retained in its level-$`k`$ bin. The retained lists are initial segments, nested as $`k`$ increases. On a side the point of index $`j`$ is an ancestor of the query exactly when it arrived first among the first $`j`$ points. These record indicators $`I_{j,\pm}`$ are independent Bernoulli variables of means $`1/j`$ across indices and sides. Independence follows from successive relative ranks and independence of the induced orders on disjoint lists. The *same* indicator is used at every level that retains the point.

Write $`D(x)=A(x)+F(x)`$ with $`A(x)=\sum_{k,\pm} H_{N_{k,\pm}(x)}`$ the conditional mean over orders. The centered part $`F`$ is a sum of independent centered indicators with weights equal to the numbers of levels retaining them. Its conditional variance is

```math
V(x)=\sum_{\pm}\sum_{k=0}^K (2k+1)
 \big(H_{N_{k,\pm}(x)}-H^{(2)}_{N_{k,\pm}(x)}\big), \tag{10}
```

where $`H_j^{(2)}=\sum_{i=1}^j i^{-2}`$ and both harmonic sums vanish at zero. Indeed $`2k+1`$ ordered pairs of levels have maximum $`k`$. Uniformly in the locations, $`V(x)=O(b^3)`$ and the conditional fourth moment of $`F(x)`$ is $`O(b^6)`$, since each weight is at most $`K+1`$ and expanding the fourth moment bounds it by $`3V(x)^2+(K+1)^2 V(x)`$.

For a random query the fraction of its bin on a given side is uniform on $`[0,1]`$. Given this fraction $`u`$, the count has binomial law of mean $`r2^{-k}u`$. Uniformly for $`k\le K`$,

```math
\|H_{N_{k,\pm}}-\log(r2^{-k})\|_2=O(1).
```

For binomial mean $`\mu`$ the comparison to $`\log(1+\mu)`$ has bounded mean-square error by the same split used for $`b_j`$ in step 1. The remaining difference is bounded in absolute value by $`\log2+|\log u|`$ since $`r2^{-k}\ge1`$. Consequently $`A(x)`$ differs from the deterministic $`2\sum_{k=0}^K(b-k\log 2)`$ by $`O(b)`$ in $`L^2`$ over sample and query. Also, in $`L^1`$,

```math
V(x)=2\sum_{k=0}^K(2k+1)(b-k\log 2)+O_{L^1}(b^2)
=c_* b^3+O_{L^1}(b^2). \tag{11}
```

The coefficient comes from integrating $`4s(b-s\log2)`$ between zero and $`b/\log2`$.

### Step 4. Concentration for a realized tree

The preceding conditional variance averages over orders at a fixed query. For (6) we need the reverse conditioning, averaging over queries for a fixed tree. We prove

```math
\frac{\langle F^2\rangle}{b^3}\longrightarrow c_*\ \text{in }L^1,\qquad
\frac{\langle F\rangle}{b^{3/2}}\longrightarrow0\ \text{in }L^2. \tag{12}
```

Drop the first $`h=\lfloor\sqrt b\rfloor`$ levels from the centered record sum and denote the rest by $`G`$. Uniformly in locations, the conditional variance of the dropped terms is at most $`2h^2 H_r=O(b^2)`$. Thus their mean-square contribution after scaling vanishes. Cauchy–Schwarz also allows replacing the scaled second moments in (12). The conditional variance $`V_G(x)`$ satisfies (11), by the conditional triangle inequality for standard deviations, with error $`o_{L^1}(b^3)`$. The fourth-moment bound remains valid.

Take independent uniform queries $`x,y`$ and condition on them and on the unordered initial points. If their length-$`h`$ prefixes differ, $`G(x),G(y)`$ are centered and independent, since they use orders from disjoint bins. Otherwise, with probability $`2^{-h}`$, their conditional second and fourth moment bounds still hold. Integrating the product $`G(x)G(y)`$ therefore gives $`\mathbb E\langle G\rangle^2\le C2^{-h}b^3`$. Similarly integrate

```math
(G(x)^2-V_G(x))(G(y)^2-V_G(y))
```

to obtain $`\mathbb E(\langle G^2\rangle-\langle V_G\rangle)^2\le C2^{-h} b^6`$. Equation (11) now gives (12).

### Step 5. Conditional central limit theorem

Given the entire initial ordered tree sample, the later queries are independent uniform points. Centered sums of the $`A`$ part have unconditional second moment at most $`Cmb^2`$ by step 3. For $`F`$ the conditional variance per query divided by $`b^3`$ tends in $`L^1`$ to $`c_*`$ by (12). Its conditional centered fourth moment is $`O_{\mathbb P}(b^6)`$ by the integrated fourth-moment estimate and Markov's inequality. Hence the conditional Lyapunov ratio for the sum is $`O_{\mathbb P}(1/m)`$ on the event that the variance is at least $`c_* b^3/2`$, whose probability tends to one. The conditional characteristic functions at the deterministic scaling $`\sqrt{c_* m b^3}`$ converge in probability to the standard Gaussian characteristic function. For example, from any subsequence take a further one along which the variance and Lyapunov conditions hold almost surely and apply the ordinary triangular-array theorem. Boundedness gives unconditional convergence.

The conditional variance calculation also gives convergence of the unconditional second moments. Since $`m\sim n`$ and $`b\sim\log n`$, (6) proves both assertions of theorem B. $`\square`$

## 3. A Poisson clock changes the leading scale

**Corollary of theorem B.** For the same fair source,

```math
\frac{S(t)-\mathbb E S(t)-tY}{\sqrt t\,(\log t)^2/\log 2}
\ \Longrightarrow\ \mathcal N(0,1),
```

with second moment tending to one. In this case the leading term comes entirely from the clock.

To see it, take $`f(n)=\mathbb E S_n`$ and the increments $`b_j`$ from step 1. Conditioning on the prefix of the next key gives

```math
f(n+1)-f(n)=\sum_{k\ge0}\mathbb E b_{\mathrm{Bin}(n,2^{-k})}
=\frac{(\log n)^2}{\log 2}+O(\log n).
```

Indeed each level through $`\lfloor\log_2 n\rfloor`$ contributes $`2\log(n2^{-k})+O(1)`$ by the binomial harmonic estimate. At later levels $`b_j\le2j`$ gives a bounded total. On $`t/2\le N(t)\le2t`$ the increment estimate shows that $`f(N(t))-f(\lfloor t\rfloor)`$ differs from $`(N(t)-\lfloor t\rfloor)(\log t)^2/\log 2`$ by at most $`C|N(t)-\lfloor t\rfloor|\log t`$. The complementary event contributes exponentially little in mean square by the Poisson tail and $`f(n)=O(n^2)`$. Centering therefore gives

```math
f(N(t))-\mathbb E f(N(t))=(N(t)-t)(\log t)^2/\log 2+O_{L^2}(\sqrt t\log t).
```

The remaining terms are $`R_{N(t)}`$ and $`(N(t)-t)Y`$. Independence of the clock from the key stream and theorem B give respective norms $`O(\sqrt t(\log t)^{3/2})`$ and $`O(\sqrt t)`$. Now apply the Poisson central limit theorem. $`\square`$

## Verification and limits

Run [`python3 code/symbol_residual_check.py`](../code/symbol_residual_check.py) from the repository root with assertions enabled. [Saved output](../results/symbol-residual.txt). The script enumerates every order of seven fixed distinct grid points. It checks the first identity in (7) at every initial size, including empty and full initial trees. For four fixed queries, it compares the exact distribution from literal Quicksort with the generating polynomial of the independent weighted record indicators. It also checks (10) with rational arithmetic and the full joint probability table for two nonconstant depths in disjoint half-intervals after dropping level zero.

The enumeration tests finite identities. It cannot verify the uniform error bounds, the passage to the Gaussian law or the growing-grid probability argument. Theorem A leaves the behavior of an individual source outside the test undecided in general.
