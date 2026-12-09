# The least log curvature from ordinary moments

**Research note · 8 December 2026.** Proposed proof awaiting independent review. A single sequence of Hankel matrix pairs recovers the infimum of $`-(\log f)''`$. A weighted version distinguishes an isolated zero of log curvature from strict negativity everywhere for the symmetric beta laws, even though the curvature tends to zero in the right tail.

Let $`X,Y`$ be independent copies with a strictly positive $`C^2`$ density $`f`$ on the line. Suppose $`f,f',f''`$ are $`O(e^{-\eta |x|})`$ for some $`\eta>0`$. This includes the [split-tree limits](split-shape.md#analyticity-and-strict-positivity). Fix $`0<c<\eta/(2\pi)`$. For symmetric beta splits one may take $`c=1`$ since every fixed exponential rate is available, also for the [limit at parameter zero](beta-zero.md).

## A finite test at each degree

For $`n\ge1`$ define
```math
 S=(X+Y)/2,\qquad D=X-Y,\qquad
 K_n(z)=\left[\frac{\operatorname{Im}\prod_{k=1}^n(1+icz/k)}{z}\right]^4 .
```
The quotient is a real polynomial, with its value at zero defined by continuity. Form two matrices indexed by $`0\le i,j\le n`$,
```math
 (M_n)_{ij}=2\,\mathbb E\!\left[S^{i+j}
    \left.\partial_z(zK_n(z))\right|_{z=D}\right],
 \qquad
 (N_n)_{ij}=\mathbb E[S^{i+j}D^2 K_n(D)].
```
By independence these use only the [ordinary moments from the split recursion](peak-criteria.md#compute-the-moments-once) through order $`6n-2`$, since $`\deg K_n\le4n-4`$. The sign test using $`M_n`$ alone needs at most order $`6n-4`$. The matrices have rational coefficients in the moments for rational $`c`$.

**Theorem.** Put $`\kappa=-(\log f)''`$. The matrix $`N_n`$ is positive definite and the least generalized eigenvalue satisfies
```math
 \boxed{\quad
 \lambda_n=\min_{v\ne0}\frac{v^\mathsf{T} M_n v}{v^\mathsf{T} N_n v}
 \ \ge\ \inf_x\kappa(x),\qquad
 \lim_{n\to\infty}\lambda_n=\inf_x\kappa(x).
 \quad}
```
The limit may be $`-\infty`$. In particular $`f`$ is log-concave if and only if $`M_n`$ is positive definite for every $`n`$. Any failure gives a negative eigenvalue at every sufficiently large degree. A finite run of positive tests alone does not prove log-concavity. The matrices need not be nested, and no speed of convergence is claimed.

## Proof

Write $`P(t)=\sum_{i=0}^n v_i t^i`$ and $`r=(\log f)'`$. The denominator is strictly positive for every nonzero $`P`$ since the density is positive and $`K_n`$ is a nonzero fourth power. With $`X=S+D/2`$ and $`Y=S-D/2`$, integrate by parts in $`D`$ at fixed $`S`$. The absolute Jacobian is one and all boundary terms vanish by exponential decay. This gives
```math
 v^\mathsf{T} M_n v
 =\mathbb E\!\left[P(S)^2D^2 K_n(D)
    \frac{r(Y)-r(X)}{X-Y}\right].
```
The quotient inside is the average of $`\kappa`$ along the segment from $`Y`$ to $`X`$, giving the lower bound. When $`\kappa\ge0`$ it must be positive somewhere, since an exponential of an affine function cannot be a probability density on the line. This gives strict positivity of the form by taking both points in a small interval of positive curvature.

**Concentration at equal arguments.** Set $`H_n=\sum_{k=1}^n 1/k`$. For any continuous $`g`$ with $`|g(z)|\le C e^{-2\pi c|z|}`$,
```math
 \frac1{cH_n}\int z^2 K_n(z)g(z)\,dz
 \longrightarrow g(0)\int_{\mathbb R}\frac{\sin^4 w}{w^2}\,dw .
 \tag{1}
```
Indeed, writing $`A_n(z)=\prod_{k=1}^n(1+icz/k)`$, we have
```math
 \log |A_n(z)|^2
 \le\int_0^\infty\log(1+c^2z^2/t^2)\,dt=\pi c|z|.
```
The inequality uses the decreasing integrand, and the integral follows by parts. The sum of the arguments has absolute value at most $`cH_n|z|`$. Thus $`|\operatorname{Im} A_n(z)|\le |A_n(z)|\min(1,cH_n|z|)`$. Substitute $`z=w/(cH_n)`$ in (1). The integrand becomes $`(\operatorname{Im} A_n(z))^4 g(z)/w^2`$, dominated by $`C\min(1,w^4)/w^2`$. For fixed $`w`$, expanding the logarithms gives $`A_n(w/(cH_n))\to e^{iw}`$ since $`\sum k^{-2}<\infty`$. This proves (1).

**Limit of the forms.** For a fixed $`P`$ use (1) on the integrals in $`S`$ of $`P(S)^2`$ times the two functions
```math
 f(x)f(y),\qquad
 \frac{f(x)f'(y)-f'(x)f(y)}{z},
 \qquad x=S+z/2,\quad y=S-z/2 .
```
The second extends at zero to $`d(S)=f'(S)^2-f(S)f''(S)=\kappa(S) f(S)^2`$. For $`|z|\le1`$ the mean value theorem gives an integrable bound after multiplication by $`P^2`$, using the derivative estimates. For $`|z|\ge1`$ use $`|x|+|y|\ge\max(2|S|,|z|)`$ to extract $`e^{-2\pi c|z|}`$ while retaining exponential decay in $`S`$. Thus the Rayleigh quotient for fixed $`P`$ tends to
```math
 \frac{\int P^2 d\,dx}{\int P^2 f^2\,dx}.
```
Its infimum over nonzero polynomials is $`\inf\kappa`$. Indeed polynomials are dense in $`L^2((|d|+f^2)\,dx)`$ by the exponential moment argument in the [polynomial test](beta-matrix.md#a-one-variable-criterion). An orthogonal function defines a finite signed measure with an exponential moment by Cauchy–Schwarz. Its Fourier transform is analytic near the real line with all derivatives zero at zero, so the measure vanishes. Thus we may approximate a continuous bump in any open interval where $`\kappa`$ is below a prescribed number greater than its infimum. Both quadratic integrals converge in the approximation. Taking the upper limit over $`n`$ with each fixed $`P`$ proves the theorem.

## A weight that distinguishes flat contacts

Keep $`N_n`$ and replace $`zK_n(z)`$ inside the derivative in $`M_n`$ by
```math
 zK_n(z)L(S,z),\qquad L(S,z)=1+S^2+z^2/12.
```
Write $`\widetilde\lambda_n`$ for the resulting least generalized eigenvalue. Moments through order $`6n-2`$ still suffice.

For a log-concave density,
```math
 \widetilde\lambda_n\ \ge\ \inf_x(1+x^2)\kappa(x),
 \qquad
 \lim_{n\to\infty}\widetilde\lambda_n=\inf_x(1+x^2)\kappa(x).
```
In fact integration by parts simply inserts $`L(S,D)`$ beside the average of $`\kappa`$. This factor is the segment average of $`1+x^2`$. The product of the averages of a positive function and its reciprocal is at least one. Multiplying by the nonnegative infimum gives the lower bound. In the limit of each fixed polynomial quotient, $`d(x)`$ is replaced by $`(1+x^2)d(x)`$, and the same density argument proves the upper bound. If log-concavity fails, that limit is negative for some fixed $`P`$, so $`\widetilde\lambda_n<0`$ eventually.

For the symmetric beta laws in the entropy scaling, $`(1+x^2)\kappa(x)\to+\infty`$ at both ends by the [right-tail theorem](beta-right-curvature.md), the [left-tail theorem](beta-left-curvature.md) and the [extension at zero](beta-left-zero.md). Thus the three cases are distinguished by this one sequence.

| Shape | Behavior of $`\widetilde\lambda_n`$ |
|---|---|
| Strictly negative log curvature everywhere | Bounded below by a positive constant |
| Log-concavity with a zero of log curvature | Positive at every degree and tending to zero |
| Failure of log-concavity | Negative at every sufficiently large degree |

The [global critical proof](critical-saddle.md) establishes the middle case at the symmetric beta threshold. At this parameter all the weighted eigenvalues are positive and converge to zero. The same three-way classification applies to every positive asymmetric beta pair by the [asymmetric right-tail estimate](asymmetric-beta.md) and [Dirichlet left-tail estimate](beta-left-curvature.md).
