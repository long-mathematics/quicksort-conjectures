# A wide interval around the local beta transition

**Research note · 8 December 2026.** Computer-assisted proof awaiting independent review. We use the notation and the certified local threshold $`a_*`$ from the [transition proof](beta-transition.md). In particular $`Z=48\mu X_a`$, $`g=\pi f_Z`$, $`D=g g''-(g')^2`$ and
```math
 x_0=5.622817253485,\qquad J=[x_0-0.01,x_0+0.01],
 \qquad W=[-5.75,42].
```

**Theorem.** For every $`12\le a\le a_*`$, the density of $`Z`$ is log-concave throughout $`W`$. Its logarithmic curvature is strictly negative there, except at the one contact point when $`a=a_*`$. Uniformly over this range,
```math
 6\cdot10^{-14}<\Pr(Z\notin W)<8\cdot10^{-14}.
```
In fact the sign outside the interior of $`J`$ in $`W`$, and the probability enclosure, hold all the way to $`a_+=12.0094953987259`$. The [local proof](beta-transition.md) supplies the sign on $`J`$ up to $`a_*`$. The [two](beta-left-curvature.md) [tail theorems](beta-right-curvature.md) control both sufficiently distant tails. At the threshold the [extended window](critical-window.md) and explicit [left](beta-left-cutoff.md) and [right](beta-right-cutoff.md) cutoffs leave two bounded gaps, now covered by [left inversion](critical-left-inversion.md) and the [positive-tilt proof](critical-saddle.md).

## Parameter interpolation and inversion

The [verifier](../scripts/check_beta_window.py) uses the previous [frequency construction](beta-transition.md#3-certifying-one-frequency-calculation), now on the parameter interval $`[12,12.01]`$. Write $`a=(2401+u)/200`$, $`-1\le u\le1`$. Use 32 roots of $`T_{32}`$ and Bernstein ellipse parameter 300. The image of the closed ellipse stays in $`\Re a>11`$, $`|\Im a|<1`$, where the bound $`e^{84}`$ on the characteristic function through frequency 29 was proved. The interpolation error for the transform is below $`5e^{84}300^{-32}<10^{-42}`$. Its interpolation norm is below 6. The same sample bounds and hence the same $`B=240`$, $`b=2.04`$ and [Fourier tail bounds](beta-transition.md#4-uniform-tail-and-parameter-differences) $`T_j`$ apply. Only $`T_0,T_1,T_2`$ are needed. No parameter derivative bound is used here.

For each integer $`c=-6,\ldots,42`$ and $`0\le k\le46`$, form
```math
 A_{c,k}(a)=\frac1{k!}\Re\int_0^{29}(-it)^k e^{-itc}\phi_a(t)\,dt.
```
Each frequency cell of length $`h=0.1`$ uses 50-point Gauss–Legendre quadrature. Expansion of $`\exp(it(Z-c))`$ about the cell midpoint through degree 53 gives a polynomial of degree at most $`53+46=99`$ after multiplying by the frequency power, so the same quadrature error argument as in the transition proof gives
```math
 \frac{2\cdot29^{k+1}(h/2)^{54}2^{53}}{54!\,k!}
 \left(\mathbb E Z^{54}+42^{54}\right).
```
The cell errors for the characteristic function are separately integrated with weight $`t^k/k!`$. The phase matrix shared by all workers has entries $`e^{-itc}`$ and the other matrix has entries $`(-it)^k\phi_a(t)/k!`$ times the quadrature weight. Matrix multiplication encloses the same finite sums.

Interpolate these normalized coefficients in $`u`$. Keep the midpoints of the first 15 Chebyshev coefficients as an ordinary polynomial $`P_{c,k}(u)`$. Let $`e_{c,k}`$ be the sum of their radii, the moduli of all discarded coefficients and $`10^{-42}29^{k+1}/k!`$. Thus $`|A_{c,k}-P_{c,k}|\le e_{c,k}`$. For $`|z|\le1/2`$ put
```math
 P_c(u,z)=\sum_{k=0}^{46}P_{c,k}(u) z^k.
```
For $`j=0,1,2`$ the difference between $`g^{(j)}(c+z)`$ and $`\partial_z^jP_c(u,z)`$ is bounded by
```math
 E_{c,j}=T_j+
 \sum_{k=j}^{46}\frac{k!\, e_{c,k}}{(k-j)!\,2^{k-j}}
 +\frac{B\,47!}{b^{48}(47-j)!\,2^{47-j}} .
```
The last term is Taylor's theorem for the truncated integral using $`\int_0^{29}t^{47}|\phi_a(t)|\,dt\le B\,47!/b^{48}`$.

## Sign and mass enclosures

Cover $`W`$ with the pieces $`W\cap[c-1/2,c+1/2]`$ and remove the interior of $`J`$ for the sign check. On each parameter-position rectangle, translate the spatial polynomial to the middle of its spatial interval. For the leftmost centers this translation precedes evaluation of the parameter interval to reduce cancellation. Form the first two derivatives before attaching the error balls of radii $`E_{c,j}`$ to the respective constant coefficients. These are pointwise enclosures. They need not describe derivatives of a common polynomial perturbation. Form $`g g''-(g')^2`$ by polynomial multiplication with these interval coefficients and evaluate on the recentered spatial interval. If the sign is unresolved, bisect one of the two axes and repeat. All 20,644 final rectangles have a strictly negative upper bound.

For the probability, integrate $`P_c`$ over each spatial piece including the entire contact window. Add a ball of radius the length of the piece times $`E_{c,0}`$. Sum the resulting polynomials **before** evaluating at the full parameter interval, divide by $`\pi`$ and subtract from 1. This preserves the cancellation in the parameter dependence of the total area.

## Reproduction

With assertions enabled, Python, `python-flint==0.9.0` and a system supporting `fork`, run from the repository root. Use fewer workers if memory is limited.

```sh
python3 scripts/check_beta_window.py --jobs 32
python3 scripts/check_beta_transition.py --jobs 26
```
The first command checks the expanded window outside $`J`$ and its full probability, and the second supplies the local crossing inside $`J`$. See the [window output](../results/beta-window.txt) and [local output](../results/beta-transition.txt).
