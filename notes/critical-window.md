# A larger curvature window at the critical beta parameter

**Research note · 8 December 2026.** Computer-assisted proof awaiting independent review. Put $`Z=48\mu_a X_a`$, with density $`f`$, score $`r=(\log f)'`$ and $`g=\pi f`$. Use the [certified local transition](beta-transition.md) $`a_*`$.

**Theorem.** At $`a=a_*`$, log curvature is negative on $`W=[-7.125,84]`$ except at the known contact $`x_*`$ near 5.622817253485, where it vanishes. Moreover
```math
 \Pr(Z\notin W)<3.4\cdot10^{-32},\qquad
 (\log(f*\varphi_s))''(y)<0
 \quad(-6.625\le y\le72,\ s>0).
```
Here $`\varphi_s`$ is the centered Gaussian of variance $`s`$. The probability estimate measures the remaining mass. It cannot decide the sign of a log derivative there. The subsequent [left inversion](critical-left-inversion.md), [finite positive-tilt check](critical-right-finite.md) and [far-right continuation](early-right.md) extend the region of known curvature. The [global proof](critical-saddle.md) completes the coverage.

## Parameter and frequency errors

The [verifier](../scripts/check_critical_window.py) treats the full bracket
```math
 a=12.0094953987258+10^{-13}u,\qquad -1\le u\le1
```
for the mass and the stronger bound $`r'<-0.001`$ on $`[-7.125,-5.75]\cup[42,84]`$. Use the [previous window](beta-window.md) **at the actual transition** in the middle. The small portion of the bracket above the transition is already known to fail there.

For $`\phi_a(t)=\mathbb E e^{itZ}`$ interpolate at the six roots of $`T_6(u)`$ up to frequency $`L=52`$. On the Bernstein ellipse of parameter $`10^{12}`$, $`\Re a>11`$, $`|\Im a|<0.051`$. By the [complex split estimates](beta-transition.md#2-interpolation-in-the-split-parameter) the beta domination factor is below $`1.00002`$ and $`48|\mu(a)-\mu(\Re a)|<0.005`$. The previous bound $`1+6t^2`$ through $`t=0.08`$ still holds. Use $`F(t)=0.1t\log(1+2000t)`$, so $`1+6t^2\le e^{F(t)}`$ there by concavity of the logarithm and the endpoint check. In the split induction the logarithm of the ratio to $`e^{F(t)}`$ is at most
```math
 \log(1.00002)+0.005t+0.2/2000-w-\tfrac12\log(1-w/11),
 \qquad w=0.1t\log 2 .
```
This is convex and negative at both endpoints $`0.08,52`$. As $`F(52)<61`$, the same analytic interpolation argument gives uniform error below $`\epsilon=2\cdot10^{-45}`$ since $`5e^{61}10^{-72}<\epsilon`$. By discrete cosine orthogonality the six cardinal polynomials satisfy
```math
 \sum_i \ell_i(u)^2=\frac{1+2\sum_{j=1}^5 T_j(u)^2}{6}\le11/6 .
```
Thus $`\sum_i|\ell_i|\le\sqrt{11}<4`$. For any six real sample balls $`z_i`$, the interpolant lies within $`4\max_i|z_i-p|`$ of the midpoint $`p`$ of the first ball, since the cardinal polynomials sum to one. This is the operation `spread` in the code.

Use the [same frequency equation and residual bounds](beta-transition.md#3-certifying-one-frequency-calculation) with $`h=0.1`$, 520 cells, 96 Chebyshev nodes per positive cell, moments through 224 and phase expansion through degree 221. The interpolation norm on these cells stays below 6 by the harmonic sum bound there. Both initial kernel errors are checked against $`10^{-139}`$. The proposed solve uses 900-bit arithmetic and its residual is enclosed independently of its stopping tolerance. At all six parameter nodes the program checks
```math
 e^{2.04t}|\phi_a(t)|<10\quad(0\le t\le52),\qquad
 |\phi_a(t)|<0.0022\quad(4.3\le t\le52).
```
Take $`B=80`$, $`b=2.04`$. Both the true and interpolated transforms are bounded by $`B e^{-bt}`$ through $`L`$, since $`40+\epsilon e^{bL}<80`$. Use $`q=0.025>4\cdot0.0022+\epsilon`$ and $`p=0.002`$ in the [split tail estimate](beta-transition.md#4-uniform-tail-and-parameter-differences). For the true transform this gives
```math
 \int_L^\infty t^j|\phi_a(t)|\,dt
 \le T_j=\frac{B^2e^{-bL}L^j}{(b-j/L)(1-2^{j+1}(q+p))}
 \qquad(0\le j\le2).
```

## Spatial inversion and mass

Use the [normalized inversion coefficients](beta-window.md#parameter-interpolation-and-inversion) $`A_{c,k}`$ through degree 67 with cutoff 52. The centers are $`-7.75,-7.5,\ldots,-6`$ at spacing $`1/4`$ followed by the integers from $`-5`$ through 89. Cut at midpoints and intersect with $`W`$. For each parameter sample and each coefficient, 74-point Gauss–Legendre integration on each frequency cell gives a total quadrature error at most
```math
 \frac{2L^{k+1}(h/2)^{80}(m_{80}^{1/80}+89)^{80}}{80!\,k!},
 \qquad m_{80}=\mathbb E Z^{80}.
```
Indeed the expansion of $`e^{it(Z-c)}`$ through degree 79 about the cell midpoint after multiplication by $`t^k`$ has degree at most 146. Use positivity of the weights and Minkowski's inequality for the remainder. The error of each frequency approximation is separately integrated against $`t^k/k!`$.

Apply the six-point enclosure to each coefficient. On each piece of radius $`R=\max |x-c|`$, the remaining radii to add to derivatives of orders $`j=0,1,2`$ are
```math
 T_j+\epsilon L^{j+1}
 +\frac{B\,68!\,R^{68-j}}{b^{69}(68-j)!}.
```
First replace the true truncated transform by its interpolant **in the integral**, costing the second term. Taylor's theorem for the inverse of that interpolant gives the last term. The bound therefore requires no amplification of the parameter interpolation error by a spatial Taylor sum.

As in the [previous sign calculation](beta-window.md#sign-and-mass-enclosures), translate the polynomial to the midpoint of each test interval, differentiate before adding the independent error balls, and check
```math
 g g''-(g')^2+0.001 g^2<0
```
on the two added intervals, bisecting when needed. For probability, integrate each sample polynomial on each piece, then sum over the full window separately at each sample before applying the six-point enclosure. Add the sum of piece lengths times the respective order-zero error bounds, divide by $`\pi`$ and subtract from one.

## Gaussian comparison at the critical value

Use the [Gaussian comparison proof](gaussian-window.md#gaussian-comparison) with endpoints $`l=-7.125`$, $`b_+=84`$, width below 92 and exterior probability below $`p_0=3.4\cdot10^{-32}`$. For $`y\in[-6.625,72]`$, posterior variance at least $`s`$ forces $`\sqrt{s}<140`$ since $`(1-p_0)e^{-92^2/(2\cdot140^2)}>e^{-1/2}`$. The verifier encloses the endpoint scores in $`(56,57)`$ and $`(-2,0)`$ respectively. The comparison intervals and strict lower bounds are
```math
 \begin{array}{c|cc|cc}
 &I_1&I_2&I_3&I_4\\ \hline
 &[-6.625,-6.5]&[-6.375,-6.25]&[61,62]&[64,65]\\  f>&9\cdot10^{-24}&7\cdot10^{-20}&5\cdot10^{-24}&5\cdot10^{-24}.
 \end{array}
```
Use the monotone score and the checked values at the left endpoints of the first two intervals, at 65, and the score signs at $`-6.25,62`$. For the third interval, positivity and monotonicity of $`f`$ in the required direction follow also from $`r(0)<0`$ in the [original comparison](gaussian-window.md#input-bounds). The score drops by more than 1 on each step of $`(-6.5,-6.4375,-6.375)`$ and by more than $`0.003`$ on each step of $`(62,63,64)`$.

On either side both intervals are closer to $`y`$ than the corresponding endpoint by at least $`\delta=0.05`$. Indeed $`2(-6.625)-l-0.05>-6.25`$ and $`2(72)-b_++0.05<61`$. Write $`W_b`$ for the lower weight in the original comparison. In its units an exterior first moment about the adjacent endpoint costs at most $`140p_0`$. This is smaller than the inward contribution from $`I_1`$ on the left or $`I_4`$ on the right, so the posterior mean $`m`$ is inside $`W`$. Hence $`|r(m)|<60`$. After integration by parts the exterior covariance contribution on either side in the same units is at most
```math
 p_0(92/0.05+(92+140)60)<5.4\cdot10^{-28}.
```
For $`m\ge-6.4375`$ use $`I_1`$ on the left, otherwise $`I_2`$. In both cases the magnitude of the negative term exceeds $`(1/8)(9\cdot10^{-24})(1/16)`$. For $`m\le63`$ use $`I_4`$ on the right, otherwise $`I_3`$. Here it exceeds $`5\cdot10^{-24}\cdot0.003`$. Both estimates exceed the exterior cost, contradicting posterior variance at least $`s`$. This proves the strict Gaussian inequality.

## Reproduction

Run the two [previous checks](beta-window.md#reproduction) and the following command with assertions enabled and `python-flint==0.9.0` on a system supporting `fork`. See the [recorded output](../results/critical-window.txt). Fewer workers can be used. The same run calls the [left tilt check](../scripts/check_left_tilt.py) for the [additional restriction on hidden contacts](left-contact.md).

```sh
python3 scripts/check_critical_window.py --jobs 26
```
