# Relative errors at superpolynomially small tail probabilities

**Proof draft, 8 December 2026.** A stopped martingale gives a finite-size tail comparison on both sides of the Quicksort law. The first range below uses only earlier literature and elementary arguments. The two longer ranges depend on the indicated proof drafts. These estimates concern tail probabilities. They do not give relative errors for individual lattice masses.

Let $`C_n`$ count comparisons in ordinary randomized Quicksort on distinct keys. Set

```math
\mu_n=2(n+1)H_n-4n,\qquad Y_n=(C_n-\mu_n)/n,
```

and let $`Z`$ have the limiting law. For either sign $`\xi\in\{-1,1\}`$ define $`V_n=\xi Y_n`$, $`V=\xi Z`$ and $`T(x)=\Pr(V>x)`$. All logarithms are natural.

## Proposed bounds

Let $`A=A_n\ge\log n`$ and $`D=\log(2+A/\log n)`$. For the appropriate row of the table, provided $`A^{3/2}B(A)=o(\sqrt n\,D)`$, we have

```math
\sup_{\substack{x\ge0\\T(x)\ge e^{-A}}}
\left|\frac{\Pr(V_n>x)}{T(x)}-1\right|
=O\left(\frac{A^{3/2}B(A)}{\sqrt n\,D}+e^{-2A}\right)=o(1).
\tag{1}
```

The same result holds with a weak inequality in the numerator.

| Tail | Bound $`B(A)`$ | Sufficient range for $`A`$ | Additional input |
|---|---|---|---|
| Either | $`A^2`$ | $`o(n^{1/7}(\log n)^{2/7})`$ | None beyond the literature cited below |
| Left | $`A`$ | $`o(n^{1/5}(\log n)^{2/5})`$ | [Left derivative draft, §§1–3](left-derivatives.md) and the bounded-error tail |
| Right | $`\log(2+A)`$ | $`o(n^{1/3})`$ | [Right-tail draft](right-tail.md) |

For example the first row compares actual probabilities as small as $`\exp(-n^{1/8})`$ to their limiting counterparts. The ranges follow directly from the condition above by splitting at $`A=n^{1/10}`$. Below this cutoff even the largest numerator $`A^{7/2}`$ is $`o(\sqrt n)`$. Above it $`D`$ is comparable to $`\log n`$ and to $`\log(2+A)`$.

For comparison, [Fill and Hung, Theorem 3.3(a)](https://arxiv.org/pdf/1903.07775#page=12) obtain a right-tail ratio on a range ending near $`(\log n)/(2\log\log n)`$ in the **argument** $`x`$. Their Theorem 3.4 gives left-tail bounds. [McDiarmid and Hayward](https://webdocs.cs.ualberta.ca/~hayward/papers/qsortjalg.pdf) estimate large deviations on the logarithmic scale. Here the cutoff is specified in terms of the **limiting probability**. The [polynomial-probability note](deviations.md) gives other error rates and treats lattice probabilities in its narrower regime.

## 1. A coupling outside an exponentially small exceptional event

Grow a random binary search tree by selecting one of the external slots uniformly at each insertion. Its internal path length has the comparison-count law. Let $`M_j=(C_j-\mu_j)/(j+1)`$ for a tree with $`j`$ keys, and let $`\mathcal F_j`$ reveal the tree history through this size. This is the [standard Quicksort martingale](https://arxiv.org/pdf/1201.6445#page=2), with the indexing shifted by one from [the rates note](rates.md). Write $`T_j`$ for the depth of the next insertion. The external depths sum to $`C_j+2j`$ by induction. Hence

```math
M_{j+1}-M_j=\frac{T_j-\mathbb E[T_j\mid\mathcal F_j]}{j+2}.
```

The martingale converges almost surely to a variable of law $`Z`$. Alternatively, bounded second moments follow from the classical variance formula and the martingale convergence theorem identifies the limit using weak convergence.

For $`z\ge2`$ let $`W_j(z)`$ be the sum of $`z^{\mathrm{depth}}`$ over the $`j+1`$ external slots, starting with $`W_0=1`$. Replacing one slot by two increases this sum by $`(2z-1)z^{T_j}`$. Therefore

```math
\mathbb E W_j(z)
=\prod_{i=1}^{j}\left(1+\frac{2z-1}{i}\right)
\le \exp(2z(1+\log j)),\qquad j\ge1.
```

With $`z=2`$ the exact expectation is $`\binom{j+3}3`$. Keeping $`z`$ adjustable yields the logarithmic gain in (1).

Fix $`n\ge3`$ and $`A\ge\log n`$. Use $`z=2+A/\log n`$ at **every** size $`j\ge n`$, with $`D=\log z`$. For the maximum external depth $`H_j^*`$ put

```math
b_j=\frac{4A+(2z+3)(1+\log j)}{D},
\qquad
\tau=\inf\{j\ge n:H_j^*>b_j\}.
```

Since $`z^{H_j^*}\le W_j(z)`$, Markov's inequality and a union bound give

```math
\Pr(\tau < \infty)\le e^{-4A}\sum_{j\ge n}e^{-3}j^{-3}\le e^{-4A}.
```

Multiply the increment at $`j`$ by $`\mathbf 1_{\{j < \tau\}}`$. This is predictable from $`\mathcal F_j`$, before the next slot is drawn. The resulting martingale differences are bounded in absolute value by $`b_j/(j+2)`$. Their squared bounds satisfy

```math
\sum_{j\ge n}\frac{b_j^2}{(j+2)^2}
\le \frac{C A^2}{nD^2}.
```

Indeed on $`[2^\ell n,2^{\ell+1}n)`$ one has $`b_j\le C A(1+\ell)/D`$ since $`z\log n\le3A`$. The block bound is summable by $`\sum_{\ell\ge0}2^{-\ell}(1+\ell)^2 < \infty`$.

Azuma's inequality applied to finite stopped sums and then almost-sure convergence give a two-sided exceptional probability at most $`2e^{-4A}`$ at threshold $`C_0 A^{3/2}/(\sqrt n\,D)`$ for sufficiently large absolute $`C_0`$. For the limit, a strict threshold exceedance implies eventual exceedance by the finite sums. On $`\{\tau=\infty\}`$ this sum is $`Z-M_n`$. Also on that event

```math
|Y_n-M_n|=\frac{|M_n|}{n}
\le\frac{b_n+O(\log n)}n=O\left(\frac{A}{nD}\right).
```

Here every internal depth is at most the maximum external depth, $`\mu_n=O(n\log n)`$, and $`\log n=O(A/D)`$. We have proved for an absolute $`C_1`$

```math
\Pr(|Y_n-Z|>d)\le 3e^{-4A},
\qquad d=\frac{C_1 A^{3/2}}{\sqrt n\,D}.
\tag{2}
```

The simpler choice $`z=2`$ throughout gives $`d=O((A+\log n)\sqrt{A/n})`$. Even that choice suffices for $`A=o(n^{1/7})`$ on both sides, $`A=o(n^{1/5})`$ with the left draft, and $`A^{3/2}\log(2+A)=o(\sqrt n)`$ with the right draft.

## 2. Bounds on the logarithmic slope

Write $`h=-T'`$ for the density of $`V`$ and $`L=-\log T`$. The limiting density is [smooth and strictly positive](https://arxiv.org/abs/math/0005235). We need

```math
L'(y)=h(y)/T(y)\le C B(A)\quad\text{whenever }T(y)\ge e^{-2A}.
\tag{3}
```

For either sign, [Zacharovas, Theorem 1](https://arxiv.org/pdf/1605.04018#page=2) gives an exponentially decreasing upper bound on the modulus of the characteristic function. Fourier inversion for $`h^{(r-1)}`$ thus gives $`\|T^{(r)}\|_\infty\le C^r(r-1)!`$ for every integer $`r\ge2`$. The half-line Landau–Kolmogorov inequality in [Fill and Hung, Lemma 2.1](https://arxiv.org/pdf/1808.00643#page=4) has constant at most $`e^2r/4`$ for first derivatives. Applying it on $`[y,\infty)`$ gives

```math
h(y)\le C r\, T(y)^{1-1/r}\|T^{(r)}\|_\infty^{1/r}
\le C' r^2 T(y)^{1-1/r}.
```

Take $`r=\lceil2A\rceil+2`$. In (3) the factor $`T(y)^{-1/r}`$ is at most $`e`$, proving the first row without a tail asymptotic.

For the **left** refinement, [the stopped-tree estimate, §§1–3](left-derivatives.md) gives $`h(y)/T(y)\asymp e^{y/b}`$, with $`b=2-1/\log 2`$. The [bounded-error estimate](limit-law.md#1-the-left-tail-at-bounded-logarithmic-error) gives $`L(y)\asymp e^{y/b}`$ as $`y\to\infty`$. This yields $`L'(y)=O(1+L(y))`$ without the finer periodic limit.

For the **right** refinement, [the proposed equivalents](right-tail.md) give $`h(y)/T(y)\sim w(y)`$ where $`y=2e^{w(y)}/w(y)`$ on the branch $`w>1`$. Thus $`w(y)\sim\log y`$. Since $`L(y)\sim y\log y`$ by [Janson, Theorem 1.1(ii)](https://arxiv.org/pdf/1508.07230#page=2), we get $`L'(y)=O(\log(2+L(y)))`$. In both refinements all $`y`$ bounded above are covered by boundedness of the density and a positive lower bound on the tail there.

## 3. Staying inside the slope estimate

Suppose $`L(x)\le A`$. On $`[x-d,x]`$ equation (3) applies by monotonicity. On $`[x,x+d]`$ it applies at least up to a first point with $`L=2A`$. Reaching such a point would require an increase of at least $`A`$, whereas the bound on the increase is $`C d B(A)=o(1)`$. Thus for all sufficiently large $`n`$,

```math
\sup_{|v|\le d}\left|\frac{T(x+v)}{T(x)}-1\right|=O(d B(A))
```

uniformly in the indicated $`x`$. Finally (2) gives

```math
T(x+d)-3e^{-4A}\le \Pr(V_n>x)\le T(x-d)+3e^{-4A}.
```

The same sandwich holds for $`\Pr(V_n\ge x)`$ because $`V`$ has no atoms. Division by $`T(x)\ge e^{-A}`$ proves (1), even with $`e^{-3A}`$ in its error term. The argument gives sufficient ranges and does not locate the boundary of relative tail approximation.
