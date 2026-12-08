# Polynomial tests for log-concavity of binary beta limits

**Research note · 8 December 2026.** This computer-assisted argument awaits independent review. It uses the [split-tree regularity argument](split-shape.md) and [beta moment recurrence](beta-shape.md).

**Theorem.** The centered binary split-tree path-length limit with symmetric $`\operatorname{Beta}(\alpha,\alpha)`$ splits fails log-concavity for every **integer** $`\alpha\ge13`$. We check each integer from 13 through 35 below. The [separate interval proof](beta-range.md) covers every real $`\alpha\ge35`$. The integer checks alone do not rule out intervening noninteger parameters. These tests give no conclusion about the number of modes.

## A one-variable criterion

Let $`Z`$ have a positive continuously differentiable density $`f`$ on the line, with $`f`$ and $`f'`$ decaying exponentially at both ends. This includes the [nondegenerate limits under study](split-shape.md#analyticity-and-strict-positivity). For any nonzero real polynomial $`P`$ put
```math
 g=\mathbb E P(Z)^2,\qquad x=\mathbb E[ZP(Z)^2],\qquad
 d=\mathbb E[(P^2)'(Z)],\qquad r=\mathbb E[(zP(z)^2)'|_{z=Z}].
```
Then $`f`$ is log-concave **if and only if**
```math
 gr-xd\ \ge\ 0\qquad\text{for every such }P .
```
Indeed, under the density $`P^2 f/g`$, integration by parts gives
```math
 \frac{gr-xd}{g^2}=-\operatorname{Cov}_{P^2 f/g}\bigl(Z,(\log f)'(Z)\bigr).
```
For a decreasing or constant logarithmic derivative this is nonnegative by the independent-copy covariance formula.

Conversely, suppose there are $`u<v`$ at which the logarithmic derivative strictly increases from $`u`$ to $`v`$. A probability giving equal mass to these two points has strictly positive covariance. By continuity this remains true after replacing the point masses by two narrow continuous bumps of equal mass. Their combined density has the form $`h^2 f`$ for a continuous compactly supported $`h`$ because $`f>0`$.

Polynomials are dense in $`L^2(\nu)`$ for $`d\nu=(1+|z|)(f+|f'|)\,dz`$. In fact any orthogonal element $`a`$ gives a finite signed measure $`a\,d\nu`$ with a two-sided exponential moment by Cauchy–Schwarz. Its Fourier transform is analytic on a strip with every Taylor coefficient at zero vanishing, so uniqueness of Fourier transforms gives $`a=0`$ almost everywhere. Approximate $`h`$ by polynomials in this space. Their squares converge to $`h^2`$ in $`L^1(\nu)`$, so the four integrals against $`f,zf,-f',-zf'`$ converge. These are exactly the quantities in the test after integrating by parts. The strict violation persists for some polynomial.

The [Gaussian criterion](gaussian-criterion.md) replaces the family of all polynomial squares by Gaussian weights with arbitrary center and variance. It also gives a stationary point test for an entire parameter interval.

## Constructing a witness from the beta split

Write $`U\sim\operatorname{Beta}(\alpha,\alpha)`$, $`\mu=\mathbb E[-U\log U-(1-U)\log(1-U)]`$ and let $`X`$ be the centered limit of [Broutin and Holmgren, Theorem 2.1](https://arxiv.org/pdf/1102.2541#page=6). Use $`Z=4\alpha\mu X`$, which preserves log-concavity. With $`a_k=\mathbb E Z^k`$ set
```math
 G_{ij}=a_k,\quad B_{ij}=a_{k+1},\quad
 D_{ij}=k a_{k-1},\quad R_{ij}=(k+1)a_k,\qquad k=i+j,
```
for $`0\le i,j\le n`$, with $`D_{00}=0`$. For the coefficient vector $`v`$ of $`P`$ in increasing degree, the four quadratic forms in these matrices are $`g,x,d,r`$ respectively.

To obtain a test vector the [verifier](../scripts/check_beta_matrix.py) solves
```math
 [R-cD-s(B-cG)]v=G e_0
```
and keeps the exact dyadic midpoints of the output. The matrix on the left tests a possible supporting slope $`-s`$ for the log density at $`c`$. The constants and degrees were chosen by numerical exploration. Neither their optimality nor the accuracy of this linear solve is needed. The proof checks the four quadratic forms afresh at the chosen vector using outward arithmetic. At $`\alpha=13`$ the choice $`n=70`$, $`c=5.75`$, $`s=0.624`$ gives
```math
 -0.000028007< (gr-xd)/g^2 < -0.000028006 .
```
For every checked integer the verified upper bound is below $`-0.00002`$.

## Computing the moments

For completeness, the fast recurrence is a rearrangement of the [beta integral identity](beta-shape.md#an-explicit-finite-parameter). Write $`M(t)=\mathbb E e^{t\mu X}`$ and define
```math
 B_i(t)=\Gamma(\alpha+i+t)/\Gamma(\alpha),\quad
 C_j(t)=\Gamma(2\alpha)/\Gamma(2\alpha+j+t),\quad
 Q_i(z)=\sum_{r=0}^{i}\frac{z^r}{r!}[t^{i-r}]B_i(t)M(t).
```
Here $`B_i(t)`$ is a gamma ratio, distinct from the moment matrix $`B`$. By expanding $`C_j(x+y)`$ in the beta integral identity, the binomial coefficients give
```math
 [t^j]e^{-\mu t}M(t)=\sum_{k=0}^j k!([t^k]C_j(t))
 [z^k]\sum_{i=0}^j Q_i(z)Q_{j-i}(z).
```
At each $`j\ge2`$ set the unknown coefficient of $`M`$ to zero temporarily, subtract the left side from the right, and divide by $`1-2B_j(0)C_j(0)>0`$. Update the constant coefficient of $`Q_j`$ with the recovered contribution. Initialize $`M(0)=1`$ and $`M'(0)=0`$. The desired moments are $`a_k=k!(4\alpha)^k[t^k]M(t)`$. All computations are finite power series through degree $`2n+1`$.

## Reproduction

With Python and `python-flint==0.9.0` run the following from the repository root.

```sh
python3 scripts/check_beta_matrix.py
```

The [recorded output](../results/beta-matrix.txt) lists degrees, slopes and normalized test values for all 23 parameters. The center is 5.75 at 13 and 6 elsewhere. A different choice of midpoint can change the last reported digits. The strict sign tests determine success.
