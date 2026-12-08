# Excluding Gaussian contacts at every smoothing variance near the beta transition

**Research note · 8 December 2026.** Computer-assisted proof awaiting independent review. Let $`U`$ have the symmetric beta law with parameter $`a`$, let $`\mu`$ be its mean split entropy, and use $`Z=48\mu X_a`$ as in the [window calculation](beta-window.md). Write $`f`$ for the density of $`Z`$, $`r=(\log f)'`$ and $`\varphi_s`$ for the centered normal density of variance $`s`$.

**Theorem.** For the [local transition](beta-transition.md) $`12.0094953987257<a_*<12.0094953987259`$,
```math
 \boxed{\quad (\log(f*\varphi_s))''(y)<0
 \quad(12\le a\le a_*,\quad -5.2\le y\le31,\quad 0<s<\infty).\quad}
```
In the [Gaussian characterization](gaussian-criterion.md) this excludes even the first contact equation $`V=s`$ throughout this region. In particular it treats arbitrarily small positive variances at the flat point of the original log density at $`a_*`$. The theorem leaves open contacts farther out and does not settle the global threshold.

The argument uses two short intervals on each side to dominate the unknown tails. The Gaussian integrals retain contributions from the entire line. Simply truncating the law to an interval of log-concavity would change the test.

## Input bounds

Put $`L=-5.75`$, $`R=42`$, $`W=[L,R]`$. The [window and transition proofs](beta-window.md) give nonincreasing $`r`$ on $`W`$ and $`\Pr(Z\notin W)<p=8\cdot10^{-14}`$. The additional bounds needed are
```math
 \begin{gathered}
 r(L)<23,\quad r(R)>-1,\quad r(-4.7)>0,\quad -0.4<r(0)<0,\quad r(25)<-0.75,\\
 r(-5)-r(-4.85)>1,\quad r(-4.85)-r(-4.75)>0.6,\\
 r(22)-r(23)>0.005,\quad r(23)-r(25)>0.009.
 \end{gathered}
```
We use four intervals, with strict lower bounds for $`f`$ on them given in the last row.
```math
 \begin{array}{c|cc|cc}
  & I_1&I_2&I_3&I_4\\ \hline
  &[-5.1,-5]&[-4.75,-4.7]&[21,22]&[25,26]\\
  f>&5\cdot10^{-8}&2\cdot10^{-6}&10^{-7}&5\cdot10^{-9}
 \end{array}
```
By the score signs it suffices to use the left endpoints of the first two intervals and the right endpoints of the last two. The function `gaussian_bands` in the [verifier](../scripts/check_beta_window.py) evaluates the same polynomials and error bounds as the window proof at these fixed points. It substitutes the spatial coordinate before evaluating on each of 64 equal parameter subintervals from 12 to 12.0094953987259. For the score it takes the quotient of the enclosures for $`\pi f'`$ and $`\pi f`$. Run `python3 scripts/check_beta_window.py --jobs 32` as in the [reproduction instructions](beta-window.md#reproduction). See the [recorded checks](../results/beta-window.txt).

## Gaussian comparison

Fix $`y`$ in the stated range and write $`w(x)=e^{-(x-y)^2/(2s)}`$, $`B=\int wf`$. Take $`m,V`$ to be the mean and variance under density $`wf/B`$. Suppose $`V\ge s`$. Jensen's inequality under this probability measure gives
```math
 B^{-1}=\mathbb E_{w}\exp((Z-y)^2/(2s))\ge
 \exp((V+(m-y)^2)/(2s))\ge e^{1/2}.
```
Thus $`\sqrt{s}<72`$, since otherwise $`B\ge(1-p)e^{-48^2/(2\cdot72^2)}>e^{-1/2}`$.

For either endpoint $`b=L,R`$ put $`d=|b-y|`$. Use the pair $`I_1,I_2`$ for $`L`$ and $`I_3,I_4`$ for $`R`$. Every point in that pair has distance at most $`d-\delta`$ from $`y`$, with $`\delta=0.05`$ on the left and $`\delta=1`$ on the right. Indeed on the left the points are at least $`0.65`$ to the right of $`L`$ and at most $`2(-5.2)-L-0.05`$. On the right they are at most $`R-16`$ and at least $`2(31)-R+1`$. Write $`W_b=e^{-(d-\delta)^2/(2s)}`$. Then $`w\ge W_b`$ on the pair. Beyond that endpoint at distance $`u\ge0`$ from it,
```math
 \frac{w(x)}{W_b}
 =\exp\!\left(-\frac{(d+u)^2-(d-\delta)^2}{2s}\right)
 \le e^{-u^2/(2s)} .
```
In particular $`u w(x)\le72W_b`$. This gives $`L<m<R`$. For example the negative contribution to $`\int(x-L)wf`$ has magnitude at most $`72p W_L`$, while $`I_1`$ alone contributes at least $`0.65\cdot0.1\cdot5\cdot10^{-8}W_L`$. Use $`I_4`$ in the same way for $`\int(R-x)wf`$.

Set $`c=r(m)`$, so $`|c|\le23`$. The covariance identity in the Gaussian characterization gives
```math
 B(V/s-1)=\int_{\mathbb R}(x-m)(f'(x)-c f(x))w(x)\,dx .
```
Inside $`W`$ the integrand is nonpositive. On each exterior half-line integrate the derivative of $`f`$ by parts. The boundary term at $`L`$ is $`(L-m)f(L)w(L)`$ and at $`R`$ it is $`-(R-m)f(R)w(R)`$, both negative. The remaining exterior contribution is bounded above by the integral there of
```math
 f(x) w(x)\left(\frac{|x-m|\,|x-y|}{s}+|c|\,|x-m|\right).
```
In units of $`W_b`$, its integral is at most
```math
 p\left(48/\delta+120|c|\right).
 \tag{1}
```
Indeed $`|x-m|\le48+u`$, $`|x-y|=d+u`$ and $`(d+u)^2-(d-\delta)^2\ge(d+u)(\delta+u)`$. Use $`z e^{-z/2}\le2/e<1`$ with $`z=(d+u)(\delta+u)/s`$ for the first term, and $`u w/W_b\le72`$ for the second.

## Strict domination on each side

The magnitude of the negative contribution from any one of the four intervals in units of its $`W_b`$ is at least the interval length times the lower bounds there for $`f`$, $`|x-m|`$ and $`|r(x)-c|`$.

* On the left (1) is at most $`3720p`$. If $`m\ge-4.85`$ use $`I_1`$, obtaining at least $`0.1\cdot5\cdot10^{-8}\cdot0.15\cdot1=7.5\cdot10^{-10}`$. Otherwise use $`I_2`$, obtaining at least $`0.05\cdot2\cdot10^{-6}\cdot0.1\cdot0.6=6\cdot10^{-9}`$. Both exceed $`3720p`$.
* On the right (1) is at most $`2808p`$. If $`m<0`$ use $`I_4`$, obtaining at least $`5\cdot10^{-9}\cdot25\cdot0.35>2808p`$. For $`m\ge0`$ we have $`|c|\le1`$, improving (1) to $`168p`$. If $`0\le m\le23`$ use $`I_4`$, obtaining at least $`5\cdot10^{-9}\cdot2\cdot0.009=9\cdot10^{-11}`$. If $`m>23`$ use $`I_3`$, obtaining at least $`10^{-7}\cdot1\cdot0.005=5\cdot10^{-10}`$. Both exceed $`168p`$.

The chosen intervals are disjoint, so the full integral is strictly negative. This contradicts $`V\ge s`$ and proves the theorem.
