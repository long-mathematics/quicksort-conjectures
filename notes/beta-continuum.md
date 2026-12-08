# Log-concavity fails for every symmetric beta parameter at least 12.75

**Research note · 8 December 2026.** This computer-assisted result awaits independent review. It strengthens the [integer tests](beta-matrix.md) to a continuum of parameters. The number 12.75 is a sufficient bound. There is no assumption of a single transition in the parameter.

Let $`U\sim\operatorname{Beta}(a,a)`$, $`H=-U\log U-(1-U)\log(1-U)`$, and $`\mu=\mathbb E H`$. For the centered binary split-tree path-length limit $`X_a`$ write $`Z=4a\mu X_a`$. The [fixed-point recurrence](beta-shape.md) gives
```math
 Z\stackrel d=UZ_1+(1-U)Z_2+T,\qquad T=4a(\mu-H).
```
Here the two copies are independent of each other and of the split.

**Theorem.** For every real $`a\ge 51/4`$, the density of $`X_a`$ fails log-concavity.

The [previous certificate](beta-range.md) covers $`a\ge35`$. On each of five closed intervals covering $`[51/4,35]`$ we use one fixed nonzero polynomial $`P`$. Set $`V=P^2`$ and define
```math
 g=\mathbb E V(Z),\qquad x=\mathbb E[ZV(Z)],\qquad
 d=\mathbb E V'(Z),\qquad r=\mathbb E[V(Z)+ZV'(Z)] .
```
The [polynomial test](beta-matrix.md#a-one-variable-criterion) requires $`gr-xd\ge0`$ for every log-concave density. We prove $`gr-xd<0`$ throughout each interval by interpolating these four functions of the parameter. Log-concavity is invariant under the positive scaling from $`X_a`$ to $`Z`$.

## A uniform analytic bound on moments

Write $`M_j(a)=\mathbb E Z^j/j!`$ for real $`a>0`$. For every real $`a_0\ge12`$, these moments extend analytically to a neighborhood of the closed complex disk $`|a-a_0|\le a_0/2`$ and on that disk satisfy
```math
 |M_j(a)|\le32^j.
```
We prove the assertion without assuming a probability distribution at complex parameters.

Put $`y=\operatorname{Re}a\ge6`$ and $`c=7/6`$. Disk geometry gives $`|a|/y\le2/\sqrt3<c`$. The complex beta integral $`\mathbb E_a`$ has density with modulus at most $`c`$ times the real $`\operatorname{Beta}(y,y)`$ density. Indeed $`B(a,a)=2^{1-2a}B(a,1/2)`$ by substitution, and
```math
 \frac{1}{B(a,1/2)}=\frac{a}{\pi} B(a+1/2,1/2).
```
The integral on the right is bounded in modulus by its counterpart at $`y`$. Thus the same domination applies to integrals of absolute values. These integrals define analytic functions of $`a`$ for the bounded real functions of the split used below, by local domination in the right half-plane.

Let $`R=(2U-1)^2`$. The [entropy series](beta-shape.md#the-limit-as-the-split-concentrates) has nonnegative coefficients and gives $`0\le\log 2-H\le R\log 2`$. Under the real law at $`y`$, $`R\sim\operatorname{Beta}(1/2,y)`$, so $`\mathbb E_y R=1/(2y+1)`$ and $`\mathbb E_y R^k\le k! y^{-k}`$. Consequently $`|\log 2-\mu(a)|\le c\log 2/(2y+1)`$ and
```math
 |T|\le4c(\log 2)(yR+c/2),\qquad
 \frac{\mathbb E_y|T|^k}{k!}
 \le (4c\log 2)^k\sum_{j=0}^k\frac{(c/2)^j}{j!}\le2\cdot4^k .
```

Now $`M_0=1`$, $`M_1=0`$. At order $`n\ge2`$ the normalized recurrence is
```math
 M_n=\mathbb E_a\sum_{i+j+k=n}
 U^i(1-U)^j M_i M_j\,T^k/k!.
```
The two terms containing $`M_n`$ have combined multiplier of modulus at most $`c\,\mathbb E_y[U^2+(1-U)^2]\le 7c/13<1`$. Hence we can solve successively for analytic moments.

For the inductive bound, initially count the two unknown terms at size $`32^n`$ each, retaining their weights. For $`n\ge3`$, $`\sum_{i+j=n}u^i(1-u)^j\le u^2+(1-u)^2`$ since equality holds at degree three and the sum decreases thereafter. For $`n=2`$ the middle term vanishes because $`M_1=0`$. For each $`k\ge1`$ the analogous sum at degree $`n-k`$ is at most one. The combined absolute majorant, including the unknown terms at the proposed bound, divided by $`32^n`$, is at most
```math
 c\left(\frac7{13}+2\sum_{k\ge1}(4/32)^k\right)
 =c\left(\frac7{13}+\frac27\right)<1 .
```
Thus after moving the unknown terms to the left the bound still holds. More explicitly, if their absolute multiplier bound is $`b_n=c\,\mathbb E_y[U^n+(1-U)^n]`$, the other terms cost less than $`(1-b_n)32^n`$ and the denominator has modulus at least $`1-b_n`$. This completes the induction.

## From samples to a whole interval

Write $`a=a_0+h t`$ with $`-1\le t\le1`$. The verifier checks $`h(\rho+\rho^{-1})<a_0`$, placing the Bernstein ellipse of parameter $`\rho>1`$ inside the disk. If $`V(z)=\sum_j v_j z^j`$, a common bound on the four analytic functions there is
```math
 B=\sum_j |v_j|(j+1)!\,32^{j+1}.
```
This follows term by term from the moment bound, including the factors from differentiation.

Interpolate each function at the $`N`$ roots of the Chebyshev polynomial $`T_N`$. For each interpolant the error on $`[-1,1]`$ is at most
```math
 E=4 B\rho^{-N}/(1-\rho^{-1}).
```
Indeed, applying the Laurent coefficient bound to the function of $`(w+w^{-1})/2`$ on $`|w|=\rho`$ bounds the degree-$`j`$ Chebyshev coefficient by $`2B\rho^{-j}`$. On the root grid $`t_k=\cos((2k+1)\pi/(2N))`$, each higher $`T_j`$ agrees with zero or with a signed lower-degree Chebyshev polynomial by the cosine identities. Its interpolant has norm at most one. Summing the two tails gives the displayed estimate.

Let $`\hat g,\hat x,\hat d,\hat r`$ be the interpolants. For $`S`$ the sum of the absolute Chebyshev coefficients of all four,
```math
 |gr-xd-(\hat g\hat r-\hat x\hat d)|\le E(S+2E).
```
Multiply in the Chebyshev basis using $`2T_iT_j=T_{i+j}+T_{|i-j|}`$. Add the sum of absolute product-difference coefficients of degrees 32 and higher to the error bound. Convert the lower terms to ordinary powers by the three-term recurrence. On each accepted subinterval the interval upper bound for this polynomial plus the complete error is strictly negative.

## Reproduction

The [verifier](../scripts/check_beta_continuum.py) imports the [finite beta moment recurrence](../scripts/check_beta_matrix.py). It chooses each $`P`$ by the [matrix construction](beta-matrix.md#constructing-a-witness-from-the-beta-split) at a reference parameter, then fixes its exact dyadic coefficients. That linear solve only proposes a witness. The sign proof uses freshly enclosed moments at each interpolation node. All numerical comparisons use Arb balls. Worker processes transfer integer mantissas and exponents of the ball midpoints and radii.

| Interval | Reference parameter | Degree of $`P`$ | Center | Slope parameter | $`\rho`$ | Nodes |
|---|---:|---:|---:|---:|---:|---:|
| [12.75, 13] | 12.75 | 90 | 5.74 | 0.62480 | 100 | 176 |
| [13, 14] | 13 | 70 | 5.75 | 0.62400 | 26 | 195 |
| [14, 16] | 14 | 40 | 6 | 0.62100 | 14 | 142 |
| [16, 17] | 16 | 24 | 6 | 0.61600 | 25 | 75 |
| [17, 35] | 20 | 17 | 6 | 0.60700 | 2.25 | 225 |

With Python, `python-flint==0.9.0` and a system supporting `fork`, run from the repository root. The second command checks the remaining half-line.

```sh
python3 scripts/check_beta_continuum.py --jobs 20
python3 scripts/check_beta_range.py
```

See the [interval output](../results/beta-continuum.txt) and [half-line output](../results/beta-range.txt). A finite interpolation grid without the above analytic error bound would not suffice.
