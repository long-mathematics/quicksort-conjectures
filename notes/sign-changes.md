# How many times can the derivatives change sign?

**Later result.** [Paper 4, Theorem 2](../output/pdf/quicksort-shape.pdf#page=13) gives exact counts of 1, 2, 3, 4, 5, 6, 7 and 10 simple zeros. Order eight is the first exception. This note records the earlier lower bounds.

[Paper 2](../papers/sign-changes/main.tex) develops the classification of bounded excess in both directions and prints the complete integer witnesses. See the [manuscript audit](../audit/manuscripts.md).

**Proposed results, 8 December 2026.** Let $`s_n`$ be the number of sign changes of the $`n`$-th derivative of the limiting Quicksort density $`f`$. Count alternations of nonzero values in increasing order, allowing infinity. We obtain

```math
s_{11}\ge13,\qquad s_n-n\longrightarrow+\infty.
```

Both lower bounds use published properties of the law and the arguments below. They require none of the other proposed tail results. The [left](left-derivatives.md) and [right](right-tail.md) derivative arguments together with [analyticity](https://arxiv.org/pdf/1605.04018#page=2) would also make every $`s_n`$ finite. The first exceptional order is at most 11. Paper 4 determines the first order. The growth rate of the excess remains open here.

[Fill's question](https://archive.birs.ca/files/2016/16w5048/files/Fill.pdf#page=46) asks about derivative sign changes. The [earlier argument](limit-law.md#3-right-tail-and-density-shape) shows that $`s_n\ge n`$ and that the excess is nondecreasing. The obstruction to infinite divisibility and [Kwaśnicki–Simon, Corollary 1.4](https://arxiv.org/pdf/1910.07752#page=3) imply an excess somewhere. Here we adapt the polynomial and transform argument in [their proof of Theorem 1.3, equations (2.8)–(2.9)](https://arxiv.org/pdf/1910.07752#page=13). We allow a fixed positive number of extra changes and retain the polynomial terms that would vanish at the minimum.

## 1. The sign polynomial

Write $`Z`$ for the variable with density $`f`$ and $`\psi(z)=\mathbb E e^{zZ}`$. We use the [Schwartz density](https://arxiv.org/abs/math/0005235), all real exponential moments and the growth of $`\log\psi(-t)`$ established below. Suppose $`s_n=n+d`$ is finite, $`n\ge1`$. Then $`d`$ is even. At sufficiently large positive arguments $`(-1)^n f^{(n)}\ge0`$. Indeed a finite alternation count gives an eventual weak sign, and integrating $`n`$ times from the right recovers the strictly positive density with sign factor $`(-1)^n`$. Similarly $`f^{(n)}\ge0`$ sufficiently far to the left. This reasoning allows zeros at which the sign stays the same. Analyticity excludes intervals of zeros. Write the sign-changing points as $`n\alpha_j`$ and set

```math
P_n(z)=\prod_{j=1}^{n+d}(1-\alpha_j z),\quad
R_n(y)=\prod_{j=1}^{n+d}(y-\alpha_j),\quad
d\mu_n(y)=\frac{(-1)^n n^{n+1}}{n!} f^{(n)}(ny)\,dy .
```

Thus $`d\nu_n=R_n\,d\mu_n`$ is a nonzero positive measure with moments of every order. Integrating by parts shows that $`\int y^j\,d\mu_n`$ vanishes for $`j<n`$ and at $`j=n+l`$ equals

```math
a_{n,l}=\binom{n+l}{l}n^{-l}\mathbb E Z^l .
```

Let $`A_n`$ denote the formal series with these coefficients. At $`z=it`$ use the actual function $`A_n(it)=\mathbb E(1-itZ/n)^{-n-1}`$. The two agree to every finite Taylor order at zero. No convergence of the moment series away from zero is required. Put $`c_{n,j}=[z^j] P_n A_n`$. Then

```math
P_n(it) A_n(it)=\sum_{j=0}^{d-1} c_{n,j}(it)^j
+(it)^d\int\frac{d\nu_n(y)}{1-ity},
\qquad c_{n,d+l}=\int y^l\,d\nu_n(y). \tag{1}
```

Indeed $`\int(1-zy)^{-1}d\mu_n=z^n A_n(z)`$ on the imaginary axis by $`n`$ integrations by parts. Divide $`R_n(y)`$ by $`1-zy`$ with remainder $`R_n(1/z)=z^{-n-d}P_n(z)`$. The quotient integrated against $`\mu_n`$ leaves only the contributions of degrees at least $`n`$ in $`y`$. After multiplication by $`z^d`$ these are polynomial terms of degree below $`d`$. Matching at zero gives (1), or one can check the moment identity directly from $`R_n(y)=y^{n+d}P_n(1/y)`$.

## 2. A finite test when $`d=0`$

Then $`\nu_n`$ is a probability measure. For every real polynomial $`p(x)=\sum_{i=0}^r p_i x^i`$, a necessary condition is

```math
\sum_{i,j=0}^r p_i p_j [z^{i+j+2}]\log A_n(z)\ge0. \tag{2}
```

First, $`-\log P_n`$ contributes $`\sum_j\alpha_j^l/l`$ in degree $`l\ge1`$. Its quadratic form is $`\sum_j\int_0^1 u\alpha_j^2 p(u\alpha_j)^2\,du\ge0`$. It remains to prove the same positivity for the formal log of $`H(z)=\int(1-zy)^{-1}d\nu_n(y)`$, since $`A_n=H/P_n`$.

For a finitely supported probability measure write $`H=v^{\mathsf T}(1-zD)^{-1}v`$, with $`D`$ diagonal on its support and $`v`$ the unit vector of square roots of its probabilities. Use the formal identity

```math
\log H=\int_0^1\frac{H-1}{1+u(H-1)}\,du.
```

For $`B=1-u vv^{\mathsf T}`$, the integrand equals $`zv^{\mathsf T}D(1-zBD)^{-1}v`$. This follows by expanding the rank-one perturbation of $`1-zD`$ or simply multiplying out. In degree $`l\ge2`$ its coefficient is

```math
w^{\mathsf T} T^{l-2}w,\qquad
T=B^{1/2}DB^{1/2},\qquad w=B^{1/2}Dv .
```

Here $`B`$ is positive semidefinite and $`T`$ is symmetric. The resulting square test is $`\|p(T)w\|^2`$. Integration preserves positivity. For an arbitrary probability measure with the needed moments, truncate and round its variable to finite grids. The relevant moments converge by domination and each log coefficient is a polynomial in finitely many moments. This proves (2).

**Certificate.** For $`n=11`$, the [verifier](../scripts/check_signs.py) supplies an explicit integer polynomial of degree 44 violating (2). It uses the [diagonal cumulant recursion and Euler bounds](../audit/limit-law.md#a-separate-recurrence-for-the-cumulants) through order 90 with 1,152 Euler terms and scale $`2^{480}`$. The integer intervals enclose scaled real values. Each division rounds the lower endpoint down and the upper endpoint up. Ordinary moments follow from the moment-cumulant recursion at convolution order one. For $`b_j=j[z^j]\log A_n`$ use

```math
b_j=j a_{n,j}-\sum_{i=1}^{j-1} b_i a_{n,j-i}.
```

The [result](../results/signs.txt) places the left side of (2) between $`-67275493`$ and $`-67275492`$. The candidate polynomial came from a numerical search for a negative direction. The verification uses only exact arithmetic and the stated tail enclosure. This excludes $`s_{11}=11`$ and hence gives $`s_{11}\ge13`$ by parity. Through Rolle's theorem the excess persists at all higher orders.

## 3. Why the excess cannot remain bounded

Suppose to the contrary there is a sequence $`n\to\infty`$ with the same finite even excess $`d`$. We will show that $`\psi`$ must be a polynomial times an exponential of a polynomial of degree at most two.

### Controlling the sign polynomials

Use the roots from §1 and write

```math
r=\#\{j:|\alpha_j|>1\},\quad
B=\prod_{|\alpha_j|>1}|\alpha_j|,\quad
S=\sum_{|\alpha_j|\le1}\alpha_j,\quad
V=\sum_{|\alpha_j|\le1}\alpha_j^2.
```

All four quantities can depend on $`n`$. On the circle of radius $`\rho=1/(1+r+|S|+V)`$ we have $`|P_n(z)|\le C B`$. Indeed the large factors divided by their moduli contribute at most $`(1+\rho)^r`$. For the small ones use $`|1-w|\le\exp(-\mathrm{Re}\,w+|w|^2/2)`$. By Cauchy's estimate and boundedness of each fixed $`a_{n,l}`$,

```math
|c_{n,j}|\le C_d B(1+r+|S|+V)^d,\qquad 0\le j\le d .
```

Fix $`T>1`$ with $`\psi(iT)\ne0`$, possible since $`\psi`$ is entire. We have $`A_n(it)\to\psi(it)`$ uniformly on each bounded real interval, by truncating $`Z`$ and using that the modulus of the integrand is at most one. At $`iT`$ equation (1) bounds the product by the preceding estimate times a constant depending on $`T,d`$, since the integral has modulus at most $`c_{n,d}`$. In contrast,

```math
|P_n(iT)|\ge B T^r(1+T^2)^{V/2}.
```

For the small factors this follows by concavity of $`\log(1+T^2 u)`$ on $`0\le u\le1`$. Taking logs gives

```math
r+V\le C_{T,d}\big(1+\log(1+r+|S|+V)\big). \tag{3}
```

We also need to control the signed sum. On a fixed short interval $`0\le t\le t_0<1`$ the functions $`A_n(it)`$ stay in a disk of radius $`1/2`$ around 1 for all sufficiently large $`n`$. The real part of the right side of (1), as a function of $`u=t^2`$, is a polynomial of degree below $`l=d/2`$ plus

```math
(-1)^l\int\frac{u^l}{1+uy^2}\,d\nu_n(y).
```

Its derivative of order $`l`$ has strict sign $`(-1)^l`$ because the differentiated integrand without that sign is $`l!/(1+uy^2)^{l+1}`$. For $`l=0`$ the real part is itself positive. Hence there are at most $`l`$ zeros of the real part on this interval. A continuous argument of the nonvanishing product starting at zero cannot travel farther than $`(l+1)\pi`$ without crossing more imaginary-axis directions. Removing the bounded argument of $`A_n`$ leaves a uniform bound on $`|\sum_j\arctan(t_0\alpha_j)|`$. Each large root costs at most $`\pi/2`$, and for the others the difference from $`t_0\alpha_j`$ is bounded by $`C\alpha_j^2`$. Therefore $`|S|\le C_d(1+r+V)`$. Inserting this in (3) bounds $`r,V,|S|`$ uniformly.

### The limiting product

The entire polynomials $`P_n/B`$ are now locally uniformly bounded by

```math
(1+|z|)^r\exp(|S||z|+V|z|^2/2).
```

Take a subsequence converging locally uniformly to an entire $`P`$. It is nonzero as a function because $`|P_n(i)|/B\ge1`$. By coefficient convergence and $`a_{n,j}\to\mathbb E Z^j/j!`$, the Taylor coefficients of the entire function $`P\psi`$ in degrees $`d+j`$ are limits of the moments $`\int y^j\,d\nu_n/B`$. In particular their even-indexed subsequence consists of nonnegative numbers satisfying all moment Cauchy–Schwarz inequalities.

Those limiting moments must vanish at every positive order. Indeed if the zeroth is zero, Cauchy–Schwarz forces the rest to be zero. If it is positive and any even moment of positive order is positive, Jensen's inequality for normalized measures bounds all its integer-multiple moments below by a geometric progression. This contradicts infinite Taylor radius. Odd moments then vanish by Cauchy–Schwarz. Thus $`P\psi`$ is a nonzero polynomial of degree at most $`d`$.

In particular $`P`$ has only finitely many zeros. Divide them out to obtain a zero-free entire function $`e^g`$ with $`g`$ entire. The displayed growth bound gives $`\mathrm{Re}\,g(z)\le C(1+|z|^2)`$. For completeness, on a circle of radius $`R`$, the positive part of $`\mathrm{Re}\,g`$ has integral $`O(1+R^2)`$ in angle, and the signed integral is fixed by its value at zero. The same bound therefore holds for the integral of its absolute value. Extracting its Fourier coefficients shows $`|[z^j]g|\le C(1+R^2)/R^j`$ for $`j\ge1`$, forcing all degrees above two to vanish. Since $`P`$ divides the polynomial $`P\psi`$ as an entire function, $`\psi`$ is a polynomial times $`e^{-g}`$.

This is impossible using just the published left-tail upper bound. Write $`b=2-1/\log 2`$. By [Janson, Theorem 1.1(i)](https://arxiv.org/pdf/1508.07230#page=2), $`\Pr(-Z>x)\le C\exp(-c e^{x/b})`$ for $`x\ge0`$ after enlarging $`C`$. Integrating the tail and substituting $`u=c e^{x/b}`$ gives, for $`t>0`$,

```math
\psi(-t)\le1+Ct\int_0^\infty e^{tx-c e^{x/b}}\,dx
\le1+Cbt\,c^{-bt}\Gamma(bt).
```

Thus $`\log\psi(-t)=O(t\log t)`$ by Stirling's formula. On the other hand, $`\psi(-t)\ge e^{Mt}\Pr(-Z>M)`$ for every fixed $`M>0`$, and the probability is positive by strict positivity of the density. Hence $`\log\psi(-t)/t\to\infty`$. The log modulus of a polynomial times an exponential quadratic on that ray is a real polynomial of degree at most two plus $`O(\log t)`$. The upper bound forces its quadratic coefficient to vanish, and the lower bound then rules out every remaining possibility. This contradiction excludes each fixed excess along an infinite subsequence.

## 4. Numerical candidate for the first exception

The [Fourier experiment](../code/shape_orders.py) computes derivatives on $`[-2,4]`$ at spacing $`0.01`$ by iterating the fixed-point equation and inverting the resulting characteristic function. With both frequency meshes, the [sampled counts](../results/shape-orders.txt) for orders one through eight were $`1,2,3,4,5,6,7,10`$. In particular the output records eleven alternating values for the eighth derivative, including a negative excursion near $`0.56`$ between positive values at $`0.20`$ and $`0.90`$.

This suggests checking order eight next. Both runs use the same cutoff and iteration count. Neither bounds the errors from iteration, interpolation, quadrature or truncation. A rigorous enclosure of those eleven signs would imply $`s_8\ge10`$. Identifying the **first** exception would also require excluding additional changes at lower orders, including between grid points and in the tails.
