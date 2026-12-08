# An independent Picard certificate for the Quicksort transform

**Research note · 8 December 2026.** A suggestion from Google Gemini shared with the project motivated this separate experiment. The argument and implementation below use no moment table or moment recursion from [Paper 4](../papers/shape/main.tex). The validated calculation covers the disk of radius one quarter. The continuation estimates below describe what one would still have to verify to replace the existing grid calculation.

Write $`\psi(z)=\mathbb E e^{zX}`$ for the centered ordinary Quicksort transform and $`g(u)=1+2u\log u+2(1-u)\log(1-u)`$. Its [fixed-point equation](https://arxiv.org/pdf/math/0005236#page=2) gives
```math
 (\mathcal T F)(z)=\int_0^1 e^{zg(u)}F(uz)F((1-u)z)\,du,\qquad \mathcal T\psi=\psi .
```
The [standalone verifier](../scripts/check_picard_seed.py) constructs a polynomial $`P`$ of degree at most 55 satisfying
```math
 \boxed{|\psi(z)-P(4z)|\le 1.737\cdot10^{-56}|z|^2\quad (|z|\le1/4).}
```
Run `python3 scripts/check_picard_seed.py` with `python-flint==0.9.0`. See the [recorded bounds](../results/picard-seed.txt). The original verifier is unchanged.

## A complete invariant ball

Take $`r=1/4`$ and functions $`F(z)=1+z^2 h(z)`$ with $`h`$ analytic inside the disk, continuous on its closure and $`\|h\|_\infty\le2`$. Use the distance $`\|(F_1-F_2)/z^2\|_\infty`$. This space is complete. Subtract the two products in the integral and use symmetry. Since $`|g|\le1`$, a Lipschitz constant is
```math
 L=2e^r\int_0^1 u^2(1+2r^2(1-u)^2)\,du
   =e^r(2/3+2r^2/15)<0.867.
```
The toll has mean zero, and $`1-2\log 2\le g\le1`$ implies $`\mathbb E g^2\le2\log 2-1`$ by multiplying the two nonnegative distances from the endpoints. The exponential remainder gives
```math
 \|(\mathcal T1-1)/z^2\|_\infty\le e^r(2\log 2-1)/2=c,\qquad
 2L+c<2.
```
This proves invariance. The analytic fixed point agrees with the centered transform by uniqueness of the Taylor coefficients. At each degree $`j\ge2`$ the coefficient multiplying the new unknown on the right is $`2/(j+1)<1`$. Only uniqueness is used here. The centered transform exists and is entire by the [split-tree moment argument](split-shape.md#exponential-moments).

## Certifying a proposed polynomial

The proposal is a projected Picard iteration with tanh–sinh quadrature. It may be replaced by any polynomial passing the following checks. Put $`x=4z`$ and $`B=\sum_j|P_j|`$. Check $`P_0=1`$, $`P_1=0`$ and $`B-1<2r^2`$. These ensure ball membership. The residual of $`F(z)=P(4z)`$ vanishes through degree one. Its uniform magnitude on $`|z|=r`$ divided by $`r^2(1-L)`$ bounds the weighted error, by the maximum modulus principle and the contraction.

The verifier represents the entire quadrature result as a polynomial in $`x`$. Its coefficient difference from $`P`$ in absolute sum is the first part of the residual bound. Three additional errors suffice.

1. Integrate over the left half by symmetry on $`[a,2a]`$ with $`a=2^{-k-1}`$ for $`1\le k\le194`$. Both omitted endpoints together cost at most $`2^{-194}B^2e^r`$.
2. On each panel the scaled Bernstein ellipse of parameter $`\rho=9/2`$ lies inside $`|u-1.5a|\le1.25a`$. Both $`u`$ and $`1-u`$ have positive real part and modulus at most one. Hence $`|g(u)|\le1+4(1/e+\pi/2)<9`$. For the exact integrand the Chebyshev coefficients at degree $`j`$ are bounded by $`2B^2 e^{9r}\rho^{-j}`$ by the Laurent expansion on the ellipse. The 46-node Gauss–Legendre rule is exact through degree 91. Positivity of weights and the uniform Chebyshev remainder bound the total error, with both halves included, by $`4B^2e^{9r}\rho^{-92}/(1-\rho^{-1})`$.
3. At the real quadrature nodes replace the exponential by its polynomial through degree 39. The total cost is at most $`B^2e^r r^{40}/40!`$.

The final comparisons use Arb at 250-bit precision. Neither a root-of-unity interpolation nor a bound on the convergence speed of the proposed polynomial iteration is needed.

## What generalizes

For a general finite conservative split with bounded centered toll $`C`$ put $`q=\mathbb E\sum_i V_i^2<1`$. On the corresponding radius-$`r`$ ball with $`\|h\|_\infty\le D`$, telescoping the product gives the Lipschitz bound $`q e^{r\|C\|_\infty+Dr^2}`$. Centering bounds the norm of the image of 1 minus 1 by $`e^{r\|C\|_\infty}\mathbb E C^2/2`$. Thus any $`D>\mathbb E C^2/(2(1-q))`$ gives an invariant contraction ball for sufficiently small $`r`$. Quadrature certification must still be adapted to the split law.

For a binary symmetric beta split of parameter $`\alpha`$ and entropy mean $`\mu`$, set $`\zeta=e^{i\theta}`$ and use positive real powers in the radial variable
```math
 G(r)=r^{\alpha-1+\zeta r/\mu}\psi(\zeta r),\qquad r>0.
```
Substituting $`v=ru`$ in the transform gives
```math
 \mathrm B(\alpha,\alpha) r^\alpha e^{-\zeta r}G(r)=(G*G)(r).
```
At $`\alpha=1`$ this reduces to the ordinary Quicksort ray equation. The identity uses the real logarithm of $`r`$ and still requires care at zero, especially for $`\alpha<1`$.

## A sufficient continuation test for ordinary Quicksort

Here is an alternative to accumulating local interpolation errors. It is a conditional estimate, not a completed numerical continuation.

Let $`z`$ range over a star-shaped region containing the seed disk with $`|z|\le100`$ and $`x=\operatorname{Re}z\le6.6`$. Suppose a continuous approximation $`F`$ starts with weighted error strictly below $`E`$ on the punctured seed disk and $`0<E\le4\cdot10^{-4}`$. It suffices to certify the **uniform** residual bound
```math
 |F(z)-\mathcal T F(z)|\le (E/8200)|z|^2
```
throughout the rest of the region. Then $`|F(z)-\psi(z)|\le E|z|^2\psi(x)`$ everywhere.

Indeed $`\psi(x)\ge1`$ and
```math
 w_x(u)=e^{xg(u)}\psi(ux)\psi((1-u)x)/\psi(x)
```
is a probability density. Convexity of the log transform bounds the product ratio by one. On the two endpoint intervals of length $`\eta=1/4096`$ one has $`0\le g\le1`$, so $`w_x\le e^{6.6}<1024`$. Thus at least half the mass is interior and
```math
 D_x=\int_0^1 2u(1-u)w_x(u)\,du\ge\eta(1-\eta)>1/4100.
```
At first contact along a ray expand the product about the true transform. Use $`|\psi(uz)|\le\psi(ux)`$ and $`u^2(1-u)^2\le2u(1-u)/8`$. After dividing by $`|z|^2\psi(x)`$ the error is at most
```math
 E/8200+(1-D_x)E+D_x|z|^2 E^2/8<E,
```
a contradiction. This argument also works for finitely many piecewise continuous panels if both one-sided residuals at each seam are bounded. Endpoints of the split integral have measure zero. The outstanding work is to bound the residual between nodes on all rays required by the grid, including the logarithmic endpoint terms. Point samples of the residual alone do not suffice.
