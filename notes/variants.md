# Optimal multi-pivot Quicksort and the effect of small lists

**Research draft, 7 December 2026.** The argument below addresses the conjectures in [Holmgren, Ischebeck, Krenn, Lesny and Neininger, v2, 30 April 2026](https://arxiv.org/pdf/2503.22334v2), abbreviated HIKLN. The counterexample argument is a proposal for review. It is existential over a short list of ordinary sorting routines. It does not identify the exact rate for a specified implementation.

## What is known and what is asked?

HIKLN study a uniformly random permutation of distinct records with a fixed number $`K`$ of pivots. Their classification tree minimizes the predictive expected comparison count at each step. Their §1.1 leaves the choice of elementary sorter for small lists open. That freedom matters here.

* Theorems 1–4 and 6 give the mean $`\alpha_K n\ln n+\beta_K n+o(n)`$, the limit $`\alpha_K\to1/\ln 2`$ as $`K\to\infty`$, variance asymptotic to $`\sigma_K^2 n^2`$, and convergence of the centered cost divided by $`n`$ to a smooth law $`Z_K`$ with convergence of exponential moments.
* Remark 5 asks if centering and integrability suffice for fixed-point uniqueness. **Yes**, by the short argument below. This also falls within older smoothing-transform theory.
* After (2), the authors conjecture a mean expansion with two further terms $`\delta_K\ln n+\epsilon_K`$ and remainder $`O(1/n)`$, and an extension of Theorem 7 to all fixed $`K`$. The latter would give $`O(n^{-1/2+\varepsilon})`$ for every $`\varepsilon>0`$ in each minimal $`L^p`$ distance ($`p\ge1`$) and in Kolmogorov distance. **These extensions cannot hold for every allowed base sorter**, according to the argument below. The obstacle is already present in the sizes of the leaves. The results proved for small $`K`$ are unaffected.

For context, see [Aumüller, Dietzfelbinger and Klaue on comparison strategies](https://arxiv.org/abs/1510.04676), [Aumüller et al. on optimal dual-pivot partitioning](https://www.cambridge.org/core/journals/combinatorics-probability-and-computing/article/abs/dualpivot-quicksort-optimality-analysis-and-zeros-of-associated-lattice-paths/180377D10918C761E5FA26BE1ACE58BC) and [Chauvin and Pouyanne on oscillations in large-arity search trees](https://chauvin.perso.math.cnrs.fr/upmary.pdf). The last paper explains the mechanism behind our choice of approach. We derive the needed estimates directly.

## Centered integrable fixed points

Write the fixed-point equation (4) as $`X\stackrel{d}{=}g(D)+\sum_{i=0}^K D_i X_i`$ where $`D`$ is uniform on the simplex, the $`X_i`$ are i.i.d. copies independent of $`D`$, and $`g`$ is the given toll. Couple any two integrable solutions of equal mean by expanding both on the same independent tree of weights and tolls to depth $`h`$. At the leaves place independent copies of a pair of these laws, independently of the tree. The difference at the root is $`\sum_{|v|=h}w_v B_v`$, where $`w_v`$ is the product of the weights on its path and $`B_v`$ is a centered integrable difference. We have $`\sum_v w_v=1`$ and

```math
\mathbb E\sum_{|v|=h}w_v^2=\left(\mathbb E\sum_iD_i^2\right)^h=(2/(K+2))^h.
```

Replace each difference by its truncation to $`|B_v|\le M`$, recentered. The expected absolute error is at most $`2\mathbb E[|B|\mathbf 1_{|B|>M}]`$ uniformly in $`h`$. The truncated sum has second moment at most $`M^2(2/(K+2))^h`$. Send $`h`$ to infinity, then $`M`$ to infinity. We have constructed couplings with expected absolute difference tending to zero, so the two laws coincide.

This is an elementary specialization. [Alsmeyer and Meiners, Theorem 2.3 and §5.3](https://arxiv.org/pdf/1009.2412) give broader background, including the ordinary Quicksort example. Here the weights have continuous marginals and sum to one, the characteristic exponent is one, the log moment $`\mathbb E\sum D_i\ln D_i`$ is finite and strictly negative, and the bounded centered toll gives a square-summable sequence of martingale increments by the same geometric bound. Their general description allows a location shift and an independent Cauchy component. Integrability excludes a nondegenerate Cauchy component.

## Why large arity obstructs a universal expansion

Take $`K=64`$, use the same optimal partition strategy and the same pivot sorter in each implementation. Use that sorter also on a terminal list of size 64, so either boundary convention at size $`K`$ gives the same cost and no size-63 leaf. On lists of size below $`K`$ use a common routine **except at size 63**, where we consider three choices.

1. Straight selection sort uses $`63\cdot62/2=1953`$ comparisons.
2. Straight insertion sort uses at least the inversion count and at most that count plus 62. Its mean therefore lies in $`[976.5,1038.5]`$.
3. Binary insertion sort uses at most $`62\cdot6=372`$ comparisons.

Write $`a`$ for a choice's mean and $`v_a`$ for its variance on a uniform list of size 63. The three means are distinct. Let $`N_n`$ count terminal lists of size 63 and $`T_n`$ count all comparisons except at these lists. Given the recursion history outside these leaves, their relative orders are independent uniform permutations. This follows from the i.i.d. continuous model by conditioning on pivots and the gap assignment of each nonpivot, as in HIKLN (7). Thus

```math
\mathbb E X_n^{(a)}=\mathbb E T_n+a\mathbb E N_n,
\qquad
\mathrm{Var}X_n^{(a)}=\mathrm{Var}(T_n+aN_n)+v_a\mathbb E N_n. \tag{1}
```

The notation $`X_n^{(a)}`$ here denotes the total comparison count, with no centering. The same $`T_n`$ and $`N_n`$ work for all three choices.

### A leaf count with a large oscillatory term

Let $`u_n=\mathbb E N_n`$. Then $`u_j=\mathbf 1_{j=K-1}`$ for $`0\le j<K`$. The pivot ranks give a uniform composition of $`n-K`$ into $`K+1`$ nonnegative parts. Hence for $`n\ge K`$,

```math
\binom nK u_n=(K+1)\sum_{j=0}^{n-K}\binom{n-j-1}{K-1}u_j.
```

The ordinary generating function $`F(z)=\sum u_n z^n`$ satisfies $`F^{(K)}=(K+1)!(1-z)^{-K}F`$. Setting $`t=-\ln(1-z)`$, $`G(t)=F(1-e^{-t})`$ gives $`P(d/dt)G=0`$ for

```math
P(s)=\prod_{j=0}^{K-1}(s+j)-(K+1)!.
```

Only the last of the first $`K`$ initial derivatives is nonzero, $`G^{(K-1)}(0)=(K-1)!`$. Therefore the Laplace transform is $`(K-1)!/P(s)`$. All roots are simple. Indeed the derivative of the product has all its roots between successive zeros of the product by Rolle's theorem. On $`[-j-1,-j]`$ for $`0\le j\le K-2`$, the product in absolute value is at most $`(j+1)!(K-1-j)!\le K!`$. Consequently

```math
F(z)=\sum_{P(s)=0}\frac{(K-1)!}{P'(s)}(1-z)^{-s}.
```

The only root with real part at least two is 2, by the product of absolute values. There is a nonreal root within $`10^{-6}`$ of $`1.772284+1.687235i`$. Run [the exact certificate](../code/certify_multipivot.py) with Python 3. For $`Q=10^6`$ it expands $`Q^K P((1772284+1687235i+z)/Q)`$ over Gaussian integers. On $`|z|=1`$ the lower bound on the linear term exceeds the sum of the upper bounds on the rest, so Rouché's theorem gives exactly one root there inside the disk.

Take a root $`s`$ of largest real part after 2, with positive imaginary part. For fixed positive real part, the product of moduli increases strictly with the absolute imaginary part. Hence only the conjugate can share that real part, and no positive real root other than 2 exists. Set $`w=s-1=\sigma+i\tau`$, so $`3/4<\sigma<1`$ and $`\tau>0`$. Extracting coefficients by the binomial formula and using the gamma ratio asymptotic gives

```math
u_n=c(n+1)+2\mathrm{Re}(b n^w)+o(n^\sigma),
\quad c=\frac{(K-1)!}{P'(2)},\quad b=\frac{(K-1)!}{P'(s)\Gamma(s)}\ne0. \tag{2}
```

Any nonpositive integer roots simply contribute polynomials in $`z`$. Along integer subsequences $`n=\lfloor\exp((2\pi j+\theta)/\tau)\rfloor`$, the phase $`n^{i\tau}`$ tends to any prescribed $`e^{i\theta}`$. Equation (2) cannot be a linear function plus $`O(\ln n)`$. By taking a difference in (1), **at most one of the three sorters** can have the conjectured mean expansion, even allowing each its own linear coefficient.

### Fluctuations of the leaf count

Let $`I=(I_0,\ldots,I_K)`$ be the child sizes. Then $`\mathbb E[N_n\mid I]=\sum_i u_{I_i}`$. The linear part of (2) sums to $`c(n+1)`$ exactly. The sum of the errors is uniformly $`o(n^\sigma)`$ because $`K`$ is fixed. Writing $`e_j`$ for the remainder in (2), we have $`\max_{0\le j\le n}|e_j|=o(n^\sigma)`$, with any bounded convention on small indices. Since $`I/n`$ converges in law to the uniform simplex vector $`D`$, on a subsequence of phase $`e^{i\theta}`$ we have

```math
\frac{\mathbb E[N_n\mid I]-c(n+1)}{n^\sigma}
\ \Longrightarrow\ 2\mathrm{Re}\left(b e^{i\theta}\sum_i D_i^w\right).
```

Here $`0^w=0`$. The variables are uniformly bounded, so second moments converge too. At a vertex the complex sum equals 1, and at the midpoint of an edge it equals $`2^{1-w}`$, of modulus greater than 1. Choose a phase separating these values after real projection. By continuity and full support the limiting variance is strictly positive. Thus along that subsequence, for some $`c_0>0`$,

```math
\mathrm{Var} N_n\ge\mathrm{Var}(\mathbb E[N_n\mid I])\ge c_0 n^{2\sigma}. \tag{3}
```

### Consequence for the proposed rate

Assume all three sorters attain the conjectured minimal $`L^2`$ rate for $`Y_n^{(a)}=(X_n^{(a)}-\mathbb E X_n^{(a)})/n`$ toward the common $`Z_K`$. The reverse triangle inequality for coupled $`L^2`$ norms implies

```math
\mathrm{Var}X_n^{(a)}=n^2\mathrm{Var}Z_K+O(n^{3/2+\varepsilon}).
```

The same implication follows if each satisfies the conjectured Kolmogorov rate. Indeed, truncate the integral of $`2t\Pr(|Y|>t)`$ at $`4\ln n`$. Theorem 4 gives uniformly bounded exponential moments at both $`+1`$ and $`-1`$, making the omitted tails $`O(n^{-4}\ln n)`$. The truncated error is at most a constant times the Kolmogorov distance times $`\ln^2 n`$, absorbed by using $`\varepsilon/2`$ in that rate.

By (1), subtract $`v_a\mathbb E N_n=O(n)`$ and interpolate the quadratic $`\mathrm{Var}(T_n+aN_n)`$ in $`a`$ from its three values. Its leading coefficient is $`\mathrm{Var}N_n`$. Interpolation cancels the common $`n^2\mathrm{Var}Z_K`$ term and yields $`\mathrm{Var}N_n=O(n^{3/2+\varepsilon})`$. Taking $`0<\varepsilon<2\sigma-3/2`$ contradicts (3). In fact even if for each sorter only one of the two proposed rates held, the same contradiction would result.

**Scope.** At least one of these implementations must fail both proposed rates. At least two fail the proposed expansion. This does not say which one fails a given assertion. The argument relies on allowing elementary base cases as in §1.1. It says nothing adverse about Theorem 7 for $`K=2,3,4`$, the general first-order results or convergence in law. Determining the actual oscillatory coefficients for a fixed conventional sorter and the sharp rates for moderate $`K`$ remain interesting questions.
