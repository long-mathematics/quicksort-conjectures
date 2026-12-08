# A lower bound on the score at any hidden left contact

**Research note · 8 December 2026.** Computer-assisted proof awaiting independent review. Fix $`a=a_*`$, the [known local threshold](beta-transition.md). Work with $`Z=-Y_a=-\mu_a X_a`$ and put $`k(t)=\log\mathbb E e^{tZ}`$. Write $`f`$ for the density of $`Z`$, $`p_t(x)=e^{tx-k(t)}f(x)`$ and $`h_s=f*\varphi_s`$ for Gaussian variance $`s`$. Thus the hidden **left** tail of the original distribution is on the positive side in this note.

**Theorem.** Suppose global log-concavity fails and $`s>0`$ is the last Gaussian contact variance. At every zero $`y>0`$ of $`(\log h_s)''`$ one has
```math
 t=-(\log h_s)'(y)>2000,\qquad 0<s<\frac{0.041}{t+15}.
```
In the scale $`48Y_a`$ this requires a score greater than $`125/3`$ and Gaussian variance below $`0.047`$. This excludes a continuum of left tilts. It does not exclude all larger tilts.

## A condition using the height of a tilt

The [critical window](critical-window.md) gives log-concavity of $`f`$ on
```math
 I=[-84/48,l],\quad l=7.125/48,\qquad
 \Pr(Z\notin I)<3.4\cdot10^{-32},
```
and $`y>6.625/48`$ by the strict Gaussian sign there. The [tilted variance bounds](left-envelope.md) give
```math
 \frac{0.021}{t+17.5}<k''(t)<\frac{K}{t+15},\qquad K=0.041,\qquad t\ge0.
 \tag{1}
```

First $`t>0`$. In fact the mode $`z`$ of the log-concave $`h_s`$ satisfies $`z<6.625/48`$. Otherwise with $`V=k''(0)<0.00274`$ the [unimodal mean-mode bound](tilt-convolution.md#consequences-for-possible-contacts) gives $`z^2\le3(V+s)`$, hence $`s>0.0035`$. Set $`W=\exp(-(Z-z)^2/(2s))`$. Maximality at $`z`$ and Jensen give $`E W\ge E\exp(-Z^2/(2s))\ge e^{-V/(2s)}`$. The mode equation gives $`z=E[Z W]/EW`$, so $`z^2\le V/EW\le V e^{V/(2s)}<0.005`$, impossible. Analyticity and log-concavity now give a negative score at $`y`$.

By [the four-crossing condition](gaussian-tilts.md#a-necessary-high-level-with-four-crossings) at this very tilt, $`s<k''(t)`$ and $`p_t`$ must cross some level strictly above $`1/\sqrt{2\pi e k''(t)}`$ at least four times with changes of sign. In that argument the Gaussian-weighted mean is $`y-st`$, so the tilt used is exactly $`t`$. Since $`p_t`$ is log-concave on $`I`$, it follows that
```math
 \sup_{x\notin I} p_t(x)>0.241\sqrt{(t+15)/K}.
 \tag{2}
```
We disprove (2) throughout $`0\le t\le2000`$.

## Dyadic bounds for the real transform

Use $`T=2688`$ and define
```math
 E(t)=k(T)-k(t)-(T-t)l.
```
The [interval calculation](../scripts/check_left_tilt.py), called by the [window verifier](../scripts/check_critical_window.py), establishes
```math
 E(1700)<-5,\qquad E(2000)<-1.68.
 \tag{3}
```
The function $`E`$ is concave with $`E(T)=0`$. Thus $`E'(2000)\ge -E(2000)/(T-2000)>0`$ and $`E`$ is increasing through 2000.

For completeness here is the full quadrature argument. Write
```math
 J(r)=\tfrac12[(1+r)\log(1+r)+(1-r)\log(1-r)],\quad
 m_0=4^{1-a}/\mathrm B(a,a).
```
The folded radius $`r=|1-2U|`$ has prior density $`m_0(1-r^2)^{a-1}`$ on $`[0,1]`$. For $`u=(1-r)/2`$, $`v=1-u`$ put $`D_t(r)=k(tu)+k(tv)-2k(t/2)`$. The split identity gives
```math
 k(t)=2k(t/2)+t(\log2-\mu_a)+\log E_0\exp(-tJ(r)+D_t(r)),
```
where $`E_0`$ denotes prior expectation. By (1), $`D_t(r)`$ is bounded below and above respectively by
```math
 C(t+2d)J\left(\frac{t r}{t+2d}\right),\qquad
 (C,d)=(0.021,17.5),\ (0.041,15).
```
Indeed these are the same symmetric second differences applied to $`C(x+d)\log(x+d)`$, whose second derivative is $`C/(x+d)`$. The recurrence stops at $`0\le t\le0.01`$, where $`0\le k(t)\le Kt^2/30`$ by (1) and centering. All tilt arguments in the verifier are exact dyadic numbers.

Both comparison exponents are nonpositive by convexity of $`J`$ and $`J(0)=0`$. The omitted integral over $`0.9<r<1`$ lies between 0 and $`0.4(0.19)^{11}<5\cdot10^{-9}`$ since $`m_0<4`$. Use 48-node Gauss–Legendre quadrature on 18 equal cells in $`[0,0.9]`$. On the complex discs of radius $`0.06`$ about each cell center the integrands are holomorphic, using principal logarithms, and bounded by $`10^{18}`$. To see this write $`z=x+iy`$, so $`|z|\le0.935`$. The real part of $`J''(z)=1/(1-z^2)`$ is positive, and $`|J''(z)|\le1/(1-0.935^2)`$. Taylor expansion on the vertical segment bounds the real part of the comparison exponent above by $`2688\cdot0.06^2/(2(1-0.935^2))`$. The positive multiple of $`J`$ in the exponent can only decrease in real part. Also $`|1-z^2|\le1+0.06^2`$ on these discs, by squaring the modulus. Thus the prefactor has modulus at most $`4(1+0.06^2)^{12}`$, giving the claimed bound. The cell half-length divided by the radius is $`5/12`$. Taylor truncation through degree 95, quadrature exactness and positivity of the weights bound the total quadrature error by $`2\cdot10^{18}(5/12)^{96}/(1-5/12)<10^{-15}`$. The verifier adds these errors before taking logarithms.

## Bounding the largest tilted density without a global shape assumption

Put $`M_t=\|p_t\|_\infty`$. We claim
```math
 M_T\le250 .
 \tag{4}
```
For the opposite tail $`x<-84/48`$ the [window Fourier bounds](critical-window.md) imply $`\|f'\|_\infty<10^5`$ by integrating the first absolute frequency moment and multiplying by $`48^2/\pi`$ to change scales. Thus $`f(x)^2\le 2\cdot10^5\Pr(Z<-84/48)`$ by integrating the triangle under the density to the left of $`x`$. Consequently $`p_t(x)\le f(x)<10^{-12}`$ here for all $`t\ge0`$.

For $`x\in I`$ and $`1000\le t\le2000`$ the verifier establishes
```math
 \frac{T}{t}p_t(x)<250 .
 \tag{5}
```
At each $`n=1000,1040,\ldots,2000`$ use two supporting lines of the concave function $`\log p_n`$ at $`x_1,x_2`$ with positive and negative slopes respectively. The lesser of the lines is bounded above by their common height at the intersection. For these evaluations use the [critical window polynomials](critical-window.md) at positions $`-j/16`$ in the $`48Y_a`$ coordinate for $`82\le j\le110`$. They give $`f(x_i)`$ after multiplying the original density by 48 and $`-(\log f)'(x_i)`$ after multiplying the original score by 48, where $`x_i=j/(16\cdot48)`$. The normalization uses the lower bound on $`k(n)`$ from the dyadic formula. The exponential of the intersection height times $`T/n`$ is below 247 at each grid point. Between consecutive points, for fixed $`x`$,
```math
 \partial_t^2\log(T p_t(x)/t)=-k''(t)+t^{-2}\ge -K/1015.
```
The excess over the chord is at most $`40^2K/(8\cdot1015)`$ in the logarithm, proving (5).

For $`x>l`$ we have $`p_t(x)\le e^{E(t)} M_T`$ when $`t\le T`$. Combining the three spatial ranges gives
```math
 \sup_{1000\le t\le2000}\frac{T}{t} M_t
 \le\max\{250,(T/1000)e^{-1.68}M_T\}.
 \tag{6}
```
Now use the split recursion under tilt $`t`$. Given $`U`$, the two summands are independent with tilts $`tU,t(1-U)`$ before scaling. For $`B=\max(U,1-U)`$ bounding the density of the larger child in supremum norm gives $`M_t/t\le E_t[M_{tB}/(tB)]`$, with posterior expectation. Start at $`T`$ and follow this larger child until $`t\le2000`$. The final argument lies in $`[1000,2000]`$. Stopping is almost surely finite because at every step before stopping the conditional probability of $`B\le0.7`$ is bounded below by a positive constant, by continuity and strict positivity on a compact range of tilts. The densities are uniformly bounded for $`1000\le t\le T`$ by [exponential decay of every fixed rate](beta-left-curvature.md#1-real-estimates-and-uniformity). Iteration up to bounded stopping times followed by dominated convergence therefore bounds $`M_T`$ by the left side of (6). Since $`(T/1000)e^{-1.68}<1`$, (4) follows.

Finally for $`x>l`$, (3)–(4) give
```math
 p_t(x)\le
 \begin{cases}
 250e^{-5}<0.241\sqrt{15/K},&0\le t\le1700,\\
 250e^{-1.68}<0.241\sqrt{1715/K},&1700\le t\le2000.
 \end{cases}
```
Together with the bound on the opposite tail, this contradicts (2) throughout the indicated range. This proves the theorem.
