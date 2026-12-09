# Optimal multi-pivot Quicksort and the effect of small lists

**Research draft, 7 December 2026.** The argument below addresses the conjectures in [Holmgren, Ischebeck, Krenn, Lesny and Neininger, v2, 30 April 2026](https://arxiv.org/pdf/2503.22334v2), abbreviated HIKLN. The [second audit](../audit/variants.md) strengthens the counterexample and records its scope. The proof here is existential over a short list of ordinary sorting routines. A [subsequent calculation](pivot-progress.md#2-selection-sort-fails-all-three-64-pivot-extensions) gives a specific example using selection sort throughout. It does not identify the exact rate for a specified implementation.

## What is known and what is asked?

HIKLN study a uniformly random permutation of distinct records with a fixed number $`K`$ of pivots. Their classification tree minimizes the predictive expected comparison count at each step. Their §1.1 leaves the choice of elementary sorter for small lists open. That freedom matters here.

* Theorems 1–4 and 6 give the mean $`\alpha_K n\ln n+\beta_K n+o(n)`$, the limit $`\alpha_K\to1/\ln 2`$ as $`K\to\infty`$, variance asymptotic to $`\sigma_K^2 n^2`$, and convergence of the centered cost divided by $`n`$ to a smooth law $`Z_K`$ with convergence of exponential moments.
* Remark 5 asks if centering and integrability suffice for fixed-point uniqueness. **Yes**, by the short argument below. This also falls within older smoothing-transform theory.
* After (2), the authors conjecture a mean expansion with two further terms $`\delta_K\ln n+\epsilon_K`$ and remainder $`O(1/n)`$, and an extension of [Theorem 7](https://arxiv.org/pdf/2503.22334v2#page=5) to all fixed $`K`$. The latter would give $`O(n^{-1/2+\varepsilon})`$ for every $`\varepsilon>0`$ in each minimal $`L^p`$ distance ($`p\ge1`$) and in Kolmogorov distance. **These extensions cannot hold for every allowed base sorter**, according to the argument below. In fact one of four implementations fails the mean expansion and both rates along the same subsequence, even at the specific exponent $`-1/2+1/25`$. The obstacle is already present in the sizes of the leaves. The results proved for small $`K`$ are unaffected.

For context, see [Aumüller, Dietzfelbinger and Klaue on comparison strategies](https://arxiv.org/abs/1510.04676), [Aumüller et al. on optimal dual-pivot partitioning](https://www.cambridge.org/core/journals/combinatorics-probability-and-computing/article/abs/dualpivot-quicksort-optimality-analysis-and-zeros-of-associated-lattice-paths/180377D10918C761E5FA26BE1ACE58BC) and [Chauvin and Pouyanne on oscillations in large-arity search trees](https://chauvin.perso.math.cnrs.fr/upmary.pdf). The last paper explains the mechanism behind our choice of approach. We derive the needed estimates directly.

## Centered integrable fixed points

Write the fixed-point equation (4) as $`X\stackrel{d}{=}g(D)+\sum_{i=0}^K D_i X_i`$ where $`D`$ is uniform on the simplex, the $`X_i`$ are i.i.d. copies independent of $`D`$, and $`g`$ is the given toll. Couple any two integrable solutions of equal mean by expanding both on the same independent tree of weights and tolls to depth $`h`$. At the leaves place independent copies of a pair of these laws, independently of the tree. The difference at the root is $`\sum_{|v|=h}w_v B_v`$, where $`w_v`$ is the product of the weights on its path and $`B_v`$ is a centered integrable difference. We have $`\sum_v w_v=1`$ and

```math
\mathbb E\sum_{|v|=h}w_v^2=\left(\mathbb E\sum_iD_i^2\right)^h=(2/(K+2))^h.
```

Replace each difference by its truncation to $`|B_v|\le M`$, recentered. The expected absolute error is at most $`2\mathbb E[|B|\mathbf 1_{|B|>M}]`$ uniformly in $`h`$. The truncated sum has second moment at most $`M^2(2/(K+2))^h`$. Send $`h`$ to infinity, then $`M`$ to infinity. We have constructed couplings with expected absolute difference tending to zero, so the two laws coincide.

This is an elementary specialization. [Alsmeyer and Meiners, Theorem 2.3 and §5.3](https://arxiv.org/pdf/1009.2412) give broader background, including the ordinary Quicksort example. To check their hypotheses, all $`K+1`$ weights are positive with continuous marginals, $`K+1>1`$, and $`m(q)=\mathbb E\sum D_i^q`$ decreases strictly from $`K+1`$ to one on $`[0,1]`$. This gives (A1)–(A3) at exponent one, and $`m(0) < \infty`$ gives (A4b). Condition (A5) holds since $`x(\ln x)^2`$ is bounded on $`(0,1]`$. The toll in (4) is bounded, centered and nonzero with positive probability, since the optimal weighted external depth is at least one whereas the entropy tends to zero near a vertex. Iteration from zero sums a martingale with orthogonal level increments of variance $`\mathbb E[g(D)^2]\cdot(2/(K+2))^h`$ at depth $`h`$, proving (C1). The homogeneous weight sum is identically one at every level. Thus their Theorem 2.3 gives the centered solution plus an independent Cauchy variable with arbitrary location and nonnegative scale, including a constant at scale zero. Integrability excludes a nondegenerate Cauchy component.

## Why large arity obstructs a universal expansion

Take $`K=64`$, use the same optimal partition strategy and the same pivot sorter in each implementation. Use that sorter also on a terminal list of size 64, so either boundary convention at size $`K`$ gives the same cost and no size-63 leaf. On lists of size below $`K`$ use a common routine **except at size 63**, where we consider four choices. Keep the last 64 elements as pivots, a fixed tie rule for classification trees and stable output within each gap as in HIKLN §3.

1. Straight selection sort uses $`63\cdot62/2=1953`$ comparisons.
2. Straight insertion sort uses at least the inversion count and at most that count plus 62. Its mean therefore lies in $`[976.5,1038.5]`$.
3. Binary insertion sort uses at most $`62\cdot6=372`$ comparisons.
4. Sort the first 32 records by selection sort, then insert the remaining 31 by straight insertion. The initial sort costs 496 comparisons. The expected number of subsequent shifts is $`\sum_{j=32}^{62}j/2=728.5`$ by uniform insertion ranks. At most 31 additional comparisons are needed, giving a mean in $`[1224.5,1255.5]`$.

Write $`a`$ for a choice's mean and $`v_a`$ for its variance on a uniform list of size 63. The four means are distinct. Let $`N_n`$ count terminal lists of size 63 and $`T_n`$ count all comparisons except at these lists. Given the recursion history outside these leaves, their relative orders are independent uniform permutations. This follows from the i.i.d. continuous model by conditioning on pivots and the gap assignment of each nonpivot, as in HIKLN (7). Thus

```math
\mathbb E X_n^{(a)}=\mathbb E T_n+a\mathbb E N_n,
\qquad
\mathrm{Var}X_n^{(a)}=\mathrm{Var}(T_n+aN_n)+v_a\mathbb E N_n. \tag{1}
```

The notation $`X_n^{(a)}`$ here denotes the total comparison count, with no centering. The same $`T_n`$ and $`N_n`$ work for all four choices. The history here records pivot information and child assignments, excluding any information about relative orders in the size-63 leaves.

### A leaf count with a large oscillatory term

Let $`u_n=\mathbb E N_n`$. Then $`u_j=\mathbf 1_{j=K-1}`$ for $`0\le j < K`$. The pivot ranks give a uniform composition of $`n-K`$ into $`K+1`$ nonnegative parts. Hence for $`n\ge K`$,

```math
\binom{n}{K} u_n=(K+1)\sum_{j=0}^{n-K}\binom{n-j-1}{K-1}u_j.
```

The ordinary generating function $`F(z)=\sum u_n z^n`$ satisfies $`F^{(K)}=(K+1)!(1-z)^{-K}F`$. Setting $`t=-\ln(1-z)`$, $`G(t)=F(1-e^{-t})`$ gives $`P(d/dt)G=0`$ for

```math
P(s)=\prod_{j=0}^{K-1}(s+j)-(K+1)!.
```

Only the last of the first $`K`$ initial derivatives is nonzero, $`G^{(K-1)}(0)=(K-1)!`$. Therefore the Laplace transform is $`(K-1)!/P(s)`$. All roots are simple. Indeed the derivative of the product has all its roots between successive zeros of the product by Rolle's theorem. On $`[-j-1,-j]`$ for $`0\le j\le K-2`$, the product in absolute value is at most $`(j+1)!(K-1-j)!\le K!`$. Consequently

```math
F(z)=\sum_{P(s)=0}\frac{(K-1)!}{P'(s)}(1-z)^{-s}.
```

The only root with real part at least two is 2, by the product of absolute values. There is a nonreal root within $`10^{-6}`$ of $`1.772284+1.687235i`$. Run [the exact certificate](../code/certify_multipivot.py) with Python 3. For $`Q=10^6`$ it expands $`Q^K P((1772284+1687235i+z)/Q)`$ over Gaussian integers. On $`|z|=1`$ the lower bound on the linear term exceeds the sum of the upper bounds on the rest, so Rouché's theorem gives exactly one root inside the disk. We need only this lower bound on the real part of a competing root, without certifying the ordering of all the roots.

Take a root $`s`$ of largest real part after 2, with positive imaginary part. For fixed positive real part, the product of moduli increases strictly with the absolute imaginary part. Hence only the conjugate can share that real part, and no positive real root other than 2 exists. Set $`w=s-1=\sigma+i\tau`$, so $`0.772283 < \sigma < 1`$ and $`\tau>0`$. Extracting coefficients by the binomial formula and using the gamma ratio asymptotic gives

```math
u_n=c(n+1)+2\mathrm{Re}(b n^w)+o(n^\sigma),
\quad c=\frac{(K-1)!}{P'(2)},\quad b=\frac{(K-1)!}{P'(s)\Gamma(s)}\ne0. \tag{2}
```

Any nonpositive integer roots simply contribute polynomials in $`z`$. Along integer subsequences $`n=\lfloor\exp((2\pi j+\theta)/\tau)\rfloor`$, the phase $`n^{i\tau}`$ tends to any prescribed $`e^{i\theta}`$. Equation (2) cannot be a linear function plus $`O(\ln n)`$. By taking a difference in (1), **at most one of the four sorters** can have the conjectured mean expansion, even allowing each its own linear coefficient.

### Fluctuations of the leaf count

Let $`I=(I_0,\ldots,I_K)`$ be the child sizes. Then $`\mathbb E[N_n\mid I]=\sum_i u_{I_i}`$. The linear part of (2) sums to $`c(n+1)`$ exactly. The sum of the errors is uniformly $`o(n^\sigma)`$ because $`K`$ is fixed. Writing $`e_j`$ for the remainder in (2), we have $`\max_{0\le j\le n}|e_j|=o(n^\sigma)`$, with any bounded convention on small indices. Since $`I/n`$ converges in law to the uniform simplex vector $`D`$, on a subsequence of phase $`e^{i\theta}`$ we have

```math
\frac{\mathbb E[N_n\mid I]-c(n+1)}{n^\sigma}
\ \Longrightarrow\ 2\mathrm{Re}\left(b e^{i\theta}\sum_i D_i^w\right).
```

Here $`0^w=0`$. The variables are uniformly bounded, so second moments converge too. At a vertex the complex sum equals 1, and at the midpoint of an edge it equals $`2^{1-w}`$, of modulus greater than 1. Choose the phase so $`b e^{i\theta}=|b|`$. Even if the midpoint has the same projected value as the vertex, near that vertex on the edge we have for $`t\downarrow0`$

```math
(1-t)^w+t^w=1+t^\sigma e^{i\tau\ln t}+O(t).
```

Along $`t=\exp(-2\pi j/\tau)`$ the real part of the perturbation is positive for sufficiently large $`j`$, since $`\sigma < 1`$. Hence the projection is nonconstant. By continuity and full support the limiting variance is strictly positive. This choice of phase also keeps the mean's oscillatory term away from zero. Along this single subsequence, for some $`c_0>0`$,

```math
\mathrm{Var} N_n\ge\mathrm{Var}(\mathbb E[N_n\mid I])\ge c_0 n^{2\sigma}. \tag{3}
```

### Simultaneous failure of the proposed rates

Write $`Y_n^{(a)}=(X_n^{(a)}-\mathbb E X_n^{(a)})/n`$ and $`V=\mathrm{Var}(Z_K)`$. Define

```math
E_n(a)=\mathbb E X_n^{(a)}-\alpha_K n\ln n-\beta_a n,
\qquad
B_n(a)=\mathrm{Var}(X_n^{(a)})-n^2 V,
```

where $`\beta_a`$ is the sorter-specific linear coefficient from Theorem 1. For any two distinct choices $`a,a'`$ formula (1) forces $`\beta_a-\beta_{a'}=(a-a')c`$. Thus on the chosen subsequence

```math
E_n(a)-E_n(a')=(a-a')\big(2|b| n^\sigma+o(n^\sigma)\big).
```

Among four distinct means at most one can satisfy $`|E_n(a)| < c_1 n^\sigma`$ at a given sufficiently large subsequence index, for a small fixed $`c_1>0`$.

By (1), the function $`B_n(a)-v_a u_n`$ on these four points agrees with the quadratic $`\mathrm{Var}(T_n+aN_n)-n^2 V`$. Its coefficient of $`a^2`$ is $`\mathrm{Var}N_n`$. For **any three** of the four points the quadratic interpolation formula gives

```math
\mathrm{Var} N_n=
\sum_{a\in J}\frac{B_n(a)-v_a u_n}
{\prod_{a'\in J,\ a'\ne a}(a-a')},\qquad |J|=3.
```

All denominators are fixed and nonzero, and $`v_a u_n=O(n)=o(n^{2\sigma})`$. By (3), at most two of the four points can have $`|B_n(a)| < c_2 n^{2\sigma}`$, for a small fixed $`c_2>0`$ independent of the triple. Thus at least one point simultaneously has large absolute mean and variance errors. Passing to an infinite further subsequence keeps that implementation fixed. Its mean error exceeds any logarithmic correction in order, and

```math
\left|\mathbb E[(Y_n^{(a)})^2]-\mathbb E Z_K^2\right|
\ge c_2 n^{2\sigma-2}.
```

To compare metrics, truncate the square at $`R^2`$ for $`R=4\ln n`$. Theorem 4 gives bounded exponential moments at both $`+1`$ and $`-1`$ for the normalized variables uniformly in $`n`$. Thus the contribution discarded from a second moment, $`\int_R^\infty 2t\Pr(|Y|>t)\,dt`$, is $`O(n^{-4}\ln n)`$. On the retained interval the difference of absolute tail probabilities is at most twice the Kolmogorov distance, using left limits at atoms. Alternatively, the truncated square is $`2R`$-Lipschitz, so the difference of its expectations is at most $`2R W_1`$ by coupling. Consequently on this same subsequence

```math
d_{\mathrm{KS}}(Y_n^{(a)},Z_K)\ge c_3\frac{n^{2\sigma-2}}{\ln^2 n},
\qquad W_p(Y_n^{(a)},Z_K)\ge W_1(Y_n^{(a)},Z_K)
\ge c_4\frac{n^{2\sigma-2}}{\ln n}
```

for all $`1\le p < \infty`$ and some positive constants $`c_3,c_4`$. Here $`W_p`$ denotes HIKLN's minimal $`L^p`$ distance. Since $`2\sigma-2 > -0.455434`$, even $`O(n^{-1/2+1/25})=O(n^{-0.46})`$ is impossible. This disproves the quantifier “for every positive $`\varepsilon`$” for that implementation.

**Scope.** At least three of the four sorters fail the mean expansion. At least two fail both metric bounds, and at least one fails all the stated extensions on a common subsequence. This argument alone does not name a sorter. A [separate coefficient calculation](pivot-progress.md#2-selection-sort-fails-all-three-64-pivot-extensions) gives an explicit example using straight selection sort for the pivots and the terminal lists. This argument uses the freedom of §1.1 and leaves intact Theorem 7 for $`K=2,3,4`$, the general first-order results and convergence in law. Determining sharp rates for moderate $`K`$ remains an interesting question.

The [terminal-list thresholds](multipivot-leaf-thresholds.md) extend the universal mean obstruction to every $`K\ge7`$ and the simultaneous mean and distribution-rate obstruction to every $`K\ge57`$. The distributional rates hold for all $`K\le25`$.
