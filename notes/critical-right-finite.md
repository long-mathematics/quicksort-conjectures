# A finite interval on the right by exponentially tilted inversion

**Research note · 8 December 2026.** Write $`Y=\mu_a X_a`$, $`M_a(z)=\mathbb E e^{zY}`$ and $`K_a(t)=\log M_a(t)`$. Throughout, $`a`$ belongs to the [certified bracket](beta-transition.md) $`|a-a_0|\le10^{-13}`$, where $`a_0=12.0094953987258`$. Positions in the reported intervals refer to $`48Y`$.

**Theorem.** The log density has strictly negative second derivative on $`[81,1449]`$ throughout the parameter bracket. At the critical value the interval overlaps the [central window](critical-window.md). The region above 1449 has probability below $`10^{-1004}`$, using the real transform bound in Chernoff's inequality at the last endpoint. The [subsequent saddle inversion](critical-saddle.md) proves strict negativity throughout that region. [Certified panels](../results/critical-right-finite.txt)

For a real tilt $`t`$ and a position $`x`$ in entropy units consider
```math
 I_t(x)=\Re\int_0^\infty y^2 e^{-iyx}\frac{M_a(t+iy)}{M_a(t)}\,dy .
```
Fourier inversion gives $`f_t''(x)=-I_t(x)/\pi`$ for the density of the tilted law. Wherever $`I_t(x)>0`$, positivity of the density implies $`(\log f_t)''(x)<0`$. Removing the tilt changes the logarithm by an affine function. A fixed tilt can therefore certify an entire interval of positions. The [interval verifier](../scripts/check_critical_right_finite.py) bounds this signed integral uniformly on each closed interval that it reports.

## Taylor coefficients from the split equation

Let $`a>0`$, $`U\sim\mathrm{Beta}(a,a)`$, $`V=1-U`$ and $`H=-U\log U-V\log V`$. The toll in entropy units is $`\mu_a-H`$. Define the following series at the origin, with rising factorials $`(w)_n`$.
```math
 b(z)=\frac{\Gamma(a+z)}{\Gamma(a)}M_a(z),\quad
 p_n(z)=(a+z)_n,\quad
 q_n(z)=(2a+z)_n e^{-\mu_a z}
 \frac{\Gamma(2a+z)\Gamma(a)}{\Gamma(2a)\Gamma(a+z)},\quad
 d_n=[z^n]p_n(z)b(z).
```
Then
```math
 [z^n]q_n(z)b(z)=\sum_{j=0}^n d_jd_{n-j}.
```
One way to obtain the identity is to introduce a formal variable $`r`$. Use the split equation for $`M_a(rt)`$, multiply it by $`t^{2a-1}e^{-t}\exp(rt\log t-\mu_a rt)/\Gamma(2a)`$ and integrate each coefficient in $`r`$ over $`0<t<\infty`$. On the left the coefficient integral is $`[z^n]\Gamma(2a+n+z)e^{-\mu_a z}M_a(z)/\Gamma(2a)`$. On the right change variables to $`s=Ut`$, $`v=(1-U)t`$. The Jacobian and the beta density give the product of two gamma densities of shape $`a`$. The log terms in the integrand separate because $`t\log t-tH(U)=s\log s+v\log v`$. At child degree $`j`$ the factor is therefore $`[z^j]\Gamma(a+j+z)M_a(z)/\Gamma(a)=d_j`$. Multiplying the two factors proves the identity. All these coefficient integrals converge since only finitely many powers of $`t`$ and $`\log t`$ occur against a gamma weight.
Centering gives $`b_0=1`$ and $`b_1=\psi(a)`$. For $`n\ge2`$ the new coefficient has multiplier $`(2a)_n-2(a)_n>0`$. This computes the Taylor coefficients of $`M_a`$ with real interval arithmetic. The [implementation](../scripts/beta_transform_coefficients.py) keeps the Pochhammer series between successive orders.

## Bounding the transform in a disk

At each of the five roots of $`T_5((a-a_0)/10^{-13})`$ use a disk in $`z`$ whose real diameter is $`[-L,R]`$. Use $`(L,d)=(4000,0.21)`$ for $`R<96`$ and $`(64000,0.32)`$ for $`R=96`$. Here $`d`$ is the exponential shift. Put
```math
 A=\frac{2RL}{R+L},\qquad p=\frac{L-R}{L+R},\qquad
 w=\frac{z}{A-pz},\qquad z=\frac{Aw}{1+pw}.
```
This maps the disk to $`|w|<1`$ and sends zero to zero. For real $`a`$, the modulus of $`F(w)=e^{dz}M_a(z)`$ is bounded on the disk by $`B=\exp(K_{\rm up}(R)+dR)`$. Its real log majorant is convex on the real diameter. At $`-L`$ the bound follows by integrating the [left variance envelope](left-envelope.md) twice, yielding $`K_a(-L)\le0.041((L+15)\log(1+L/15)-L)<dL`$ for both choices. At the right endpoint use the upper grid from the [real split recursion](tilted-fourier-tail.md), with spacing $`1/64`$. Compute the Taylor polynomial $`P`$ of $`F`$ through degree $`N=1740`$ by formal composition.

Put $`m=N+1`$, $`r=|w|`$. For $`0<r<1`$ Poisson integration gives
```math
 \left|F(w)-P(w)+r^{2m}P(1/\overline w)\right|\le B r^m .
```
Indeed, if $`w=re^{i\phi}`$, integrate $`F(e^{i(\phi+\theta)})e^{-im\theta}`$ against the normalized Poisson kernel at $`r`$, then multiply by $`r^m`$. Fourier mode $`j`$ receives the multiplier $`r^{m+|j-m|}e^{ij\phi}`$. All modes of degree at least $`m`$ thus keep their values at $`w`$, and the lower modes give the displayed correction. The integral has modulus at most $`Br^m`$. The boundary values exist because the inverse map has its pole outside the closed disk. Finally multiply by $`e^{-dz}`$ to recover the original transform.

## Interpolation over the critical parameter bracket

Uniform parameter control matters because the critical value is specified by an equation. Set $`p_0=\Re a`$, $`b=|\Im a|`$ and $`d=10^{-4}`$. On the Bernstein ellipse of parameter $`10^6`$ in $`(a-a_0)/10^{-13}`$ one has both $`|p_0-a_0|<5.1\cdot10^{-8}`$ and $`b<5.1\cdot10^{-8}`$. For $`0\le\sigma=\Re z\le100`$, $`|z|\le200`$, the following bound holds.
```math
 |M_a(z)|\le M_{p_0}(\sigma)e^{d|z|^2}.
```
First take $`|z|\le1`$ and the larger complex parameter disk of radius $`0.02`$ around $`p_0`$. All finite split iterates $`M^{[n]}`$ starting at 1 obey $`|M^{[n]}(z)-1|\le0.01|z|^2`$ there. Indeed the [beta domination and mean bounds](beta-transition.md#2-interpolation-in-the-split-parameter) give $`|dP_a|\le(|a|/\Re a)\,dP_{\Re a}`$, $`|\mu'(a)|<0.003`$, $`|W|<0.7`$, $`\mathbb E_{\Re a}|W|^2<0.002`$ for $`W=\mu_a-H`$, and $`\mathbb E_a W=0`$. Also $`\mathbb E_{\Re a}(U^2+V^2)<0.53`$. Expand the exponential through the linear term for the toll alone. For the child error terms use $`|e^{zW}|\le 1+e^{0.7}|W|`$, $`U^2+V^2\le1`$ and $`U^2V^2\le1/16`$. The resulting scalar inequality is checked in the verifier. Cauchy's bound for the parameter Taylor coefficients on this disk bounds the difference from the real iterate at $`p_0`$ by $`0.01b|z|^2/(0.02-b)`$. The real iterate at complex $`z`$ has modulus at most $`M_{p_0}(\sigma)`$ by conditional Jensen applied to the finite tree. This starts the claimed estimate.

For larger $`|z|`$ prove the bound by induction on iteration depth. The factor from the two child majorants, relative to $`e^{d|z|^2}`$, is $`e^{-2d|z|^2UV}`$. Integrate against the real split posterior at $`\sigma`$ with the full child transforms. Since $`K_{p_0}`$ is convex with $`K_{p_0}(0)=0`$, the product of child transforms divided by the parent transform is at most one. The posterior mass of $`\min(U,V)<0.0005`$ is below $`0.01`$, by integrating $`2\cdot10^7 u^{11}`$ on the smaller half and allowing a factor $`e^{0.68\sigma}`$. On the complementary event $`UV\ge0.0005\cdot0.9995`$. Using $`1-e^{-v}\ge0.99v`$ for $`0\le v\le0.01`$, the logarithmic saving is at least $`0.99^2\,2d|z|^2\cdot0.0005\cdot0.9995`$. The extra modulus from the complex beta and toll has logarithm at most $`b^2/(2\cdot11^2)+0.003b|z|`$. The saving absorbs this for $`|z|\ge1`$. Normal families and convergence at real parameters give the analytic extension and the stated bound on the ellipse.

Chebyshev aliasing now gives a uniform interpolation error bounded by $`6\cdot10^{-30}M_{\rm up}(\sigma)e^{d|z|^2}`$ at the five roots. Their real cardinal polynomials have total absolute value at most 3 by discrete cosine orthogonality and Cauchy–Schwarz. The verifier encloses the interpolant around the middle node by three times the largest sample displacement plus the disk truncation errors. It uses a common positive dyadic normalizer close to $`M_a(t)`$ and encloses the ratio to the true normalizer.

## Spatial and frequency quadrature

For a tilt $`t`$ truncate the integral at $`\Omega`$ and bound its omitted part in absolute value using the [iterated contour estimate](tilted-fourier-tail.md) and, at cutoff 8, the [absolute integral obtained from complex samples](small-tilted-frequency-tail.md). On each frequency cell of length $`1/4`$ use positive 16-point Gauss–Legendre quadrature. On the complex frequency disk of radius 1 about the cell center the integrand divided by the dyadic normalizer $`m`$ is bounded by $`(\Omega+1)^2 e^B/m`$ when $`l\le48x\le h`$, with $`B=\max(K_{\rm up}(t-1)+h/48,K_{\rm up}(t+1)-l/48)`$. This follows by convexity of $`K_a(v)-vx`$ over the real tilt interval. Taylor expansion through degree 31 followed by exact quadrature on this polynomial gives an integrated error at most twice this bound times $`\Omega\,8^{-32}/(1-1/8)`$.

Space is partitioned into intervals of length 1 in the $`48Y`$ scale. Evaluate the weighted sum at each midpoint. Everywhere else on that interval its variation is at most $`1/96`$ times the sum of each summand's absolute-value bound times its frequency, since $`|e^{iv}-1|\le |v|`$. Partition endpoints for the tilt panels are chosen using approximate means. The verification of adjacent endpoints, the spatial variation estimate and the comparison between the truncated lower bound and the Fourier tail establish the result on the full continuum. The source and [recorded output](../results/critical-right-finite.txt) give the verified panels.


The transcript reproduces the proof in stages. The six window samples and five degree-1740 moment tables were generated during verification. The final pass uses those tables to regenerate each disk polynomial and verify all interval comparisons. The standalone command regenerates every table from the split equations.
