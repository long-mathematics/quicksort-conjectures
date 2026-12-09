# The highest point and central curvature for a Beta(2,2) split

**Research note · 8 December 2026.** This computer-assisted argument awaits independent review. It treats a single parameter of the [binary beta family](beta-shape.md).

Let $`U\sim\operatorname{Beta}(2,2)`$, $`H(u)=-u\log u-(1-u)\log(1-u)`$, $`\mu=\mathbb EH(U)=7/12`$ and $`\beta=1/\mu`$. Take the centered finite-variance solution
```math
 X\stackrel d=UX_1+(1-U)X_2+C(U),\qquad C(u)=1-\beta H(u),
```
with independent copies independent of the split, in the normalization of [Broutin and Holmgren, Theorem 2.1](https://arxiv.org/pdf/1102.2541#page=6). Write $`f`$ for its density and $`\ell=\log f`$.

For three uniformly sampled distinct keys, the median has rank $`j`$ among $`n`$ keys with probability $`(j-1)(n-j)/\binom{n}{3}`$. Its limiting rank fraction therefore has density $`6u(1-u)`$ on $`(0,1)`$. Using this pivot rule at each recursive call gives the Beta(2,2) split. See [Rösler (1991), §5](https://www.numdam.org/item/ITA_1991__25_1_85_0.pdf#page=15) for the median pivot version.

**Theorem.** The density has a unique global maximum, at
```math
 -0.1525920397372382794 < m < -0.1525920397372382792.
```
Moreover $`\ell''<0`$ on $`[-5/4,87/8]`$ and $`\ell'''>0`$ on $`[-5/4,79/8]`$. The total probability outside the interval of negative log curvature satisfies
```math
 4.0128\cdot10^{-25}<\Pr(X\notin[-5/4,87/8])<4.013\cdot10^{-25}.
```
There the density is below $`4.66\cdot10^{-12}`$. The subsequent [global median-of-three proof](../research/limiting-densities/median-of-three/beta2-global-proof.pdf) extends $`\ell''<0`$ to every real position. Its [verification package](../research/limiting-densities/median-of-three/beta2_work/README.md) covers the two tails and the intervening finite intervals.

The [verifier](../scripts/check_beta2.py) uses Python with `python-flint==0.9.0` and a Linux fork process pool. Run `python3 scripts/check_beta2.py` from the repository root. It regenerates all data in memory. See the [recorded output](../results/beta2.txt).

## A compact transform bound

Let $`M(t)=\mathbb E e^{tX}`$. The [split-tree argument](split-shape.md#exponential-moments) gives all real exponential moments. We use $`M(t)\le e^{2t^2}`$ for $`|t|\le4`$. It suffices by induction over the finite tree sums and Fatou's lemma to verify
```math
 \mathbb E\exp\{tC(U)-4t^2U(1-U)\}\le1.
```
For $`1/8\le |t|\le4`$ the code checks subintervals of length $`1/64`$. It partitions $`[0,1/2]`$ into cells of length $`1/512`$, uses symmetry, bounds the decreasing toll by endpoint values and uses the left endpoint for $`u(1-u)`$. Weights follow from the beta CDF $`3u^2-2u^3`$. The same mesh gives $`\mathbb E C^2<0.05`$. For $`|t|\le1/8`$ the exponent $`W`$ has mean $`-0.8t^2`$, is at most $`1/8`$ and satisfies $`\mathbb E W^2\le2t^2(0.05+t^2)`$. Taylor's theorem gives the desired bound. In particular $`|M(z)|\le e^{32}`$ for $`|\Re z|\le4`$.

## Fast moment recurrence

Set $`F(z)=M(\mu z)`$, $`B(z)=\Gamma(2+z)F(z)`$ and $`a_n=[z^n]\Gamma(2+n+z)F(z)`$. Then
```math
 [z^n]\Gamma(4+n+z)e^{-\mu z}F(z)
 =6\sum_{i+j=n}a_i a_j .
```
Indeed, insert the split equation and expand in $`x=zu`$ and $`y=z(1-u)`$, replacing $`z`$ by $`x+y`$ in the gamma factor. For the term of bidegree $`(i,j)`$ integrate against the beta density with extra powers $`u^{i+x}(1-u)^{j+y}`$. The denominator $`\Gamma(4+i+j+x+y)`$ cancels at $`i+j=n`$.

The initial coefficients of $`B`$ are $`1,1-\gamma`$ with Euler's constant $`\gamma`$. In the recurrence factor the shifted gamma functions into $`\Gamma(2+z)`$ times rising factorials. At order $`n\ge2`$ the coefficient of the unknown $`[z^n]B`$ after rearrangement is $`(n+3)!-12(n+1)!>0`$. This yields coefficients through order 275. Division by $`\Gamma(2+z)`$ and rescaling give those of $`M`$.

## Frequency panels

Put $`\phi(y)=M(iy)`$ and $`U_*(y)=y e^{i\beta y\log y}\phi(y)`$ on the positive half-axis, with $`U_*(0)=0`$. The split equation gives
```math
 \tfrac16 y^2 e^{-iy}U_*(y)=(U_* * U_*)(y).
```
Keep the first interval $`[0,1]`$ exact. On each unit interval $`[n,n+1]`$ for $`1\le n<218`$ approximate $`U_*(n+z)`$ by a polynomial $`P_n(z)`$ of degree below 80. We detail the changes to the [ordinary Quicksort construction, Section 6](../papers/shape/orders.tex).

Use nodes $`z_i=(1+\cos((2i+1)\pi/160))/2`$. The same Chebyshev remainder argument gives interpolation norm below 6 and uniform error for exact nodal values at most
```math
 e_n=\frac{2R(n+3)}{R-1/2}
 \frac{\exp(2R^2+\beta R(1+\log(n+3)))}{\rho^{80}-\rho^{-80}},
 \qquad \rho=2R+\sqrt{4R^2-1},
```
with $`R=1.48`$ for $`n=1`$ and $`R=2.45`$ otherwise. The circle about $`n+1/2`$ stays in the right half-plane. For the complex argument $`w`$ there, use $`|w|\le n+3`$, $`|\Re w\arg w|\le|\Im w|`$ and $`|\Im w\log|w||\le1/e`$ when $`|w|<1`$.

For $`n=1`$ evaluate at the nodes using $`M`$ through degree 259 with error at most $`2e^{32}2^{-260}`$ before multiplying by the other factors. If $`\epsilon_1`$ bounds the nodal discrepancies, set $`E_1=e_1+6\epsilon_1`$.

At $`n\ge2`$ use the convolution equation at the nodes. The two terms involving the new polynomial add to
```math
 2\int_0^{z_i}U_*(v)P_n(z_i-v)\,dv .
```
The remaining terms use already computed polynomials and the exact first cell. Polynomial pieces integrate by the factorial identity in Section 6. First-cell moments are integrals of $`v^{k+1}e^{i\beta v\log v}\phi(v)`$. Use $`M`$ through degree 254 with error at most $`(4/3)e^{32}4^{-255}<10^{-125}`$. In each power integral truncate the phase exponential before term 120, with error below $`(2/e)^{120}/120!<10^{-180}`$, and use the integration-by-parts recurrence of Section 6. The code adds the latter error to each integral before combination and the former to the resulting moment.

Let $`W`$ map the new monomial coefficients to the left side of the convolution equation minus the displayed new terms, and $`T`$ map coefficients to nodal values. Solve for candidate coefficients and recompute the residual using interval arithmetic. Let $`\epsilon_n`$ bound its maximum modulus times $`6/n^2`$. Denote uniform error and modulus bounds by $`E_j,b_j`$, with $`E_0=0,b_0=1`$. For each previous polynomial use the smaller of $`j+1`$ and the sum of absolute coefficients of $`P_j((1+z)/2)`$ plus $`E_j`$. The normalized error from the known parts is bounded by
```math
 D_n=\frac6{n^2}\sum_{j=0}^{n-1}(2b_j+E_j)
 \max(E_{n-1-j},\mathbf1_{\{j>0\}}E_{n-j}).
```
Indeed the convolution difference is the convolution of the sum and the difference. For the first factor on panel $`j`$ the second argument lies in one of the indicated cells or in the new cell. The latter contribution uses the exact first factor twice, bounded by $`2v`$ for $`0\le v\le1`$, with integral at most one.

For $`2\le n<8`$ compute $`T^{-1}`$ by the discrete cosine formula for Chebyshev interpolation and enclose
```math
 A_n=\tfrac16(n+1)^2\|(WT^{-1})^{-1}\|_\infty<3.
```
Apply this inverse to the nodal difference between the candidate and the interpolant of the true solution. The latter contributes at most $`6e_n/n^2`$ in normalized residual since the difference vanishes at nodes and the new integral has kernel mass at most one. Therefore use
```math
 E_n=e_n+6 A_n(\epsilon_n+D_n+6e_n/n^2).
```
For $`n\ge8`$ directly absorb the new integral's error after interpolation, giving $`E_n=(e_n+6(\epsilon_n+D_n))/(1-36/n^2)`$. All 217 bounds are below $`10^{-37}`$.

## Fourier inversion and the maximum

Recompute $`b_j`$ with the common bound $`10^{-37}`$. Put $`L=218`$, $`S=\sum_{j<L} b_j`$ and $`D=\sum_{i,j<L,\ i+j\ge L-2} b_i b_j`$. For $`J(T)=\int_L^T y^3|\phi(y)|\,dy`$ convolution gives
```math
 J(T)\le6\left(D+2S J(T)/L^2+(J(T)/L^2)^2\right).
```
The three terms count zero, one or two arguments above $`L`$, using $`\int_L^T |U_*|\le J(T)/L^2`$. The right side at $`J=12D`$ is strictly below $`12D`$, so continuity gives $`J(\infty)\le12D<3.1\cdot10^{-27}`$. Also $`\|f'\|_\infty\le(S+12D/L^2)/\pi<27`$.

For $`0\le k\le3`$ approximate $`\pi f^{(k)}(x)`$ by the real part of the positive-half-axis integral of $`(-iy)^k\phi(y)e^{-ixy}`$. On each frequency cell use 56-point Gauss–Legendre, recovering $`\phi`$ from the polynomial or, on the first cell, the Taylor polynomial through degree 159. On $`[j/8,(j+1)/8]`$ expand the spatial phase about its midpoint through degree 112. Multiplying the absolute error by $`L^{3-k}`$ gives at most
```math
 12D+\frac{4L(L+2)^3 e^{32}}{4^{112}}
 +2L^4\,10^{-37}+2L^4\frac{(L/16)^{113}}{113!}<3.6\cdot10^{-27}.
```
The quadrature term uses the radius-two circle about each midpoint, with $`|M(iw)|\le e^8`$ and $`|e^{-ixw}|\le e^{24}`$ for $`|x|\le12`$. Taylor exactness through degree 111 and positive weights give the bound. The last two terms account for substitutions and the imaginary exponential remainder.

Add each error ball to the constant coefficient. On dyadic subintervals recenter the polynomials and check the signs of $`f`$, $`ff''-(f')^2`$ and, up to $`79/8`$, $`f^2 f'''-3ff'f''+2(f')^3`$ by interval evaluation. Positive powers of $`\pi`$ do not affect signs. The checks certify both curvature claims, opposite derivative signs at the stated mode bounds and $`f(-1/8)>1.34`$.

We also integrate the quadrature sum over $`[l,r]=[-5/4,87/8]`$, replacing the phase by
```math
 \int_l^r e^{-ixy}\,dx=\frac{e^{-ily}-e^{-iry}}{iy}.
```
Every quadrature node is positive. The uniform inversion bound before the spatial expansion applies at every $`x`$ in this interval, so the error for the area before division by $`\pi`$ is at most $`(r-l)\,3.6\cdot10^{-27}/L^3`$. Subtracting the enclosed probability from one proves the two-sided bound in the theorem. At any exterior point with height $`h`$, the global derivative bound forces at least $`h^2/54`$ of probability farther out, by integrating the outward linear lower bound. Thus $`h<4.66\cdot10^{-12}`$ and the unique central maximum is the unique global maximum.

As an independent, coarser check, Taylor evaluation of $`M(\pm3.4)`$ through degree 259 with remainder $`e^{32}(3.4/4)^{260}/(1-3.4/4)`$ gives both $`\Pr(X<-1.25)`$ and $`\Pr(X>2)`$ below $`1.30^2/54`$ by Chernoff's inequality. This alone would suffice for uniqueness of the global maximum.
