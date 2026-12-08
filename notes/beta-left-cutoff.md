# A numerical left cutoff from the split variance recursion

**Research note · 8 December 2026.** Proposed proof awaiting independent review. Use the reflected entropy variable $`Z=-Y_a=-\mu_a X_a`$, $`k(t)=\log\mathbb E e^{tZ}`$ and the [variance envelope](left-envelope.md). Throughout $`12\le a\le12.01`$.

**Theorem.** In the original $`48Y_a`$ coordinates, for every Gaussian smoothing variance including zero the log curvature is strictly negative on $`(-\infty,-380]`$. In reflected entropy coordinates we prove this at every point $`k'(t)+st`$ for $`t\ge10^{84}`$ and every added Gaussian variance $`s\ge0`$.

The large tilt is used only through its logarithm for the spatial cutoff. The proof compares the centered tilted transform with an average of Gaussian transforms. The variance of that mixture need not converge to a constant.

## Centered moments

Write $`E_t`$ for tilted expectation, $`W_t=\sqrt t(Z-k'(t))`$ under this tilt, $`F(t)=t k''(t)`$ and $`G(t)=t^{3/2}k'''(t)`$. Thus $`F,G`$ are the second and third centered moments of $`W_t`$. We prove
```math
 |G(t)|<1000t^{-0.3}\qquad(t>0).
 \tag{1}
```
Use the posterior split and notation $`u,v,r,A`$ of the [variance proof](left-envelope.md#the-variance-recursion), so $`r=|1-2u|`$ and $`A(u)`$ is the conditional mean of $`Z`$. Under this split let $`B=\sqrt t(A-E_t A)`$ and $`D=uF(tu)+vF(tv)`$. The conditional centered contribution from the children is the sum of independent $`\sqrt u W_{tu}`$ and $`\sqrt v W_{tv}`$. Expanding the cube gives
```math
 G(t)=E_t[u^{3/2}G(tu)+v^{3/2}G(tv)]
          +3\operatorname{Cov}_t(B,D)+E_t B^3 .
 \tag{2}
```
The bound $`k''(t)<K/(t+15)`$ with $`K=0.041`$ gives $`E_t e^{|W_t|}\le2e^{0.041}`$ for $`t\ge4`$ by Taylor's formula with increments $`\pm\sqrt t`$. For $`0<t<4`$, $`E_t e^{|Z-k'(t)|}<4`$ by increments $`\pm1`$, using $`0\le k'(t)<0.01`$, $`k(5)\le25K/30`$ and $`k(-v)\le v^2`$ on $`0\le v\le1`$ from the [opposite tilt bound](beta-right-cutoff.md#constants-and-real-tilts). Thus $`|G|`$ is at most $`12e^{0.041}`$ on $`[4,10^4]`$ and at most 192 below 4 by $`|x|^3\le6e^{|x|}`$. This starts (1).

Suppose $`t\ge10^4`$ and (1) holds below $`t`$. The [folded potential bound](left-envelope.md#a-bound-for-symmetric-functions-of-the-split) and integration by parts with $`r^{2j-1}`$ give
```math
 E_t r^{2j}\le(2j-1)!!/(0.95t)^j .
```
Put $`B_0=\sqrt t(A(u)-A(1/2))`$. From the formula for $`A'`$ there, the absolute derivative of $`A`$ with respect to $`r`$ is bounded by $`\operatorname{arctanh}r+|F(tu)-F(tv)|/2`$ since the difference of the two $`k'`$ terms opposes the entropy derivative and has magnitude at most $`K`$ times its magnitude. The integral of $`\operatorname{arctanh}`$ from 0 to $`r`$ is bounded by $`(\log2)r^2`$ by its positive series. Hence
```math
 |B_0|\le\sqrt t(r^2+0.021r),\qquad
 \|B\|_4\le 2\left(\frac{105^{1/4}}{0.95\sqrt t}
             +\frac{0.021\cdot3^{1/4}}{\sqrt{0.95}}\right)<0.125.
```
On $`r\le1/2`$ use $`F'(x)=F(x)/x+G(x)/\sqrt x`$ for $`x\ge t/4`$ up to $`3t/4`$. With $`M=1000(t/4)^{-0.3}`$ this gives $`|F(tu)-F(tv)|\le(4K+2\sqrt t M)r`$. Integrating in $`r`$, and using the preceding crude bound on $`r>1/2`$, yields
```math
 |B_0|\le \sqrt t\,r^2(1.05+\sqrt t M/2),\qquad
 \|B\|_2\le\|B_0\|_2\le 2/\sqrt t+1.4\cdot1000t^{-0.3}.
 \tag{3}
```
Also $`0.020<D<0.041`$ since the lower variance envelope gives $`D\ge0.021(1-35/t)`$. Thus the last two terms of (2) together cost at most $`(0.0315+0.125^2)\|B\|_2`$ by Cauchy–Schwarz and the range of $`D`$. The first term costs at most $`1000t^{-0.3} E_t[u^{1.2}+v^{1.2}]`$. This expectation is at most $`2^{-0.2}+0.6/\sqrt{0.95t}<0.877`$ by the derivative in $`r`$. These bounds strictly exclude a first contact in (1). In particular (3) holds unconditionally.

## High frequencies

Let $`\phi_t(y)=E_t e^{iyZ}`$. For $`0\le t\le4`$,
```math
 |\phi_t(y)|\le3e^{-0.00005|y|}.
```
Indeed use the [untilted bound](beta-right-cutoff.md#all-higher-frequencies) $`2e^{-0.0001|y|}`$ and apply three lines on $`0\le\Re z\le8`$ to $`\mathbb E[e^{zZ}]e^{0.001(z-iy)^2}`$. On the two boundaries the bounds are $`2e^{0.0000025-0.0001|y|}`$ and $`e^{0.152}`$, using $`k(8)<0.088`$. Divide by $`e^{k(t)}\ge1`$ and the real Gaussian factor at $`t+iy`$.

Thus the tilted density is below 20000 by inversion, and $`E_t Z^2<0.003`$ by the variance and mean bounds. For $`y\ne0`$ put $`\eta=10^{-6}\min(1,|y|)`$. Inside $`[-1,1]`$ the set where $`yx`$ is within $`\eta`$ of any fixed phase modulo $`2\pi`$ has length at most $`(2+|y|/\pi)2\eta/|y|<6\cdot10^{-6}`$. Taking the phase of the characteristic function, at least 0.8 probability has cosine at most $`\cos\eta`$. Consequently
```math
 |\phi_t(y)|\le 1-2\cdot10^{-13}\min(1,y^2)\qquad(0\le t\le4).
```
Put $`D_0(z)=\min(z^2,|z|)`$, $`L_0(z)=\min(z^2,1)`$, $`c=10^{-22}`$ and $`d=10^{-14}`$. As in the [split Fourier induction](beta-left-curvature.md#2-the-original-tilted-laws), we obtain
```math
 |\phi_t(tz)|\le e^{-ct D_0(z)-d L_0(z)}\qquad(t\ge1).
 \tag{4}
```
For fixed nonzero $`z`$ it holds strictly on $`[1,4]`$ by the gap for $`|tz|\le10^5`$ and the exponential estimate above that. For $`0\le t<1`$, $`|\phi_t(tz)|e^{ctD_0(z)}\le e^{10^{-17}L_0(z)}`$ by the modulus bound one below the same cutoff and the exponential estimate above. At a first later contact at least one child tilt is at least one, and both are with probability above $`1/2`$ by $`E_t r^2\le1/22`$. The modulus of the split integral divided by the proposed bound is at most $`e^{10^{-17}L_0}(1+e^{-dL_0})/2<1`$, proving (4).

For $`t\ge10^{84}`$ let $`g_t(q)=E_t e^{iqW_t}`$. Taking $`z=q/\sqrt t`$ in (4) gives
```math
 \int_{10^{13}}^\infty q^2|g_t(q)|\,dq
 \le\int_{10^{13}}^\infty q^2 e^{-10^{-9}q}\,dq<10^{-100}.
 \tag{5}
```

## A finite tree for the central frequencies

Expand the posterior recursion from tilt $`t\ge10^{84}`$, assigning mass $`p`$ and tilt $`tp`$ to a node. Stop a branch at $`p\le10^{-28}`$. Also stop it at any split with $`r>1/2`$, declaring the tree bad in that case. Every continuing child has mass at most $`3/4`$ of its parent's, so at most 230 splitting levels are needed. There are at most $`10^{28}`$ active nodes per level. Each has tilt above $`10^{56}`$, so the conditional probability of a bad split is below $`64\cdot10^{-112}`$ by the fourth moment bound on $`r`$. The probability of any bad split is below $`10^{-78}`$.

The sum of the shifts over split nodes is $`H=\sum\sqrt p\,B_{tp}`$, where the subscript indicates the node's tilt. Include the shift at a bad split if one occurs. At each level, given the preceding levels, these terms are centered and independent. Their total conditional variance is at most $`10^{-26}`$ by (3) and $`\sum p\le1`$. Thus $`E|H|\le230\cdot10^{-13}`$. On a good tree, conditional on the splits,
```math
 W_t=H+\sum_{\rm leaves}\sqrt p\,W_{tp}
```
in law with independent leaf variables. Every leaf has $`10^{-28}/4<p\le10^{-28}`$. In particular $`0.020<F(tp)<0.041`$. For these leaf tilts $`v=tp`$, increments $`\pm4\sqrt v`$ give $`E_v\cosh(4W_v)\le e^{0.656}`$ by the upper variance bound, so $`E_v W_v^4\le24(e^{0.656}-1)/4^4<0.09`$ and $`E_v|W_v|^3<1`$.

For $`|x|\le0.1`$ Taylor expansion gives
```math
 |g_v(x)-e^{-F(v)x^2/2}|\le |x|^3,\qquad
 |g_v(x)|\le e^{-0.009x^2}.
```
For the second estimate, $`|g_v(x)|^2`$ is the expectation of the cosine for the difference of independent copies. That difference has fourth moment below $`2\cdot0.09+6\cdot0.041^2<0.2`$, so the square is at most $`1-0.020x^2+0.2x^4/24`$.

For $`0\le q\le100`$ compare $`g_t(q)`$ with the expectation on good trees of $`\exp(-q^2\sum p F(tp)/2)`$, taking zero on bad trees. The absolute error is at most
```math
 10^{-78}+q E|H|+q^3\,10^{-14}<2\cdot10^{-8},
```
by telescoping the product and $`\sum p^{3/2}\le10^{-14}`$. The comparison function is at least $`(1-10^{-78})e^{-0.041q^2/2}`$. For $`100\le q\le10^{13}`$ the second leaf estimate gives $`|g_t(q)|\le10^{-78}+e^{-0.009q^2}`$.

It follows that $`\Re\int_0^u q^2 g_t(q)\,dq>0`$ for every $`u>0`$. Indeed $`\Re g_t>0.97`$ through 1, the integrated comparison error through 100 is below 0.007, and the remaining absolute cost is below 0.001 by the last bound and (5). The cumulative sign persists for the full integral with multiplier $`e^{-s t q^2/2}`$ by integration by parts. This is the centered transform multiplier after adding a Gaussian of variance $`s`$ before tilting and scaling. Fourier inversion therefore gives a strictly negative second derivative at the centered tilted mean. Removing the tilt preserves log curvature, proving the asserted sign at $`k'(t)+st`$.

Finally at any zero or positive log curvature with $`s>0`$ and positive position $`y=k'(t)+st`$, the [centered tilt inequality](gaussian-tilts.md#a-centered-test-with-variance-between-zero-and-one) forces $`s<k''(t)`$. This also holds at $`s=0`$. The map from $`t\ge0`$ to $`y`$ is onto the nonnegative half-line by the lower variance bound. Such a point must have $`t<10^{84}`$ and therefore
```math
 48y<48\cdot0.041\big(\log(1+10^{84}/15)+1\big)<380.
```
Reflecting back gives the stated cutoff.
