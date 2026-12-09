# Small frequency cutoffs for right-tilted inversion

In entropy units let $`Y=\mu_a X_a`$, $`M(z)=\mathbb E e^{zY}`$, $`K(t)=\log M(t)`$ and
```math
 H_\Omega(t)=\int_\Omega^\infty y^2\frac{|M(t+iy)|}{M(t)}\,dy .
```
Throughout the [certified critical parameter bracket](beta-transition.md), the following uniform bounds hold on $`65\le t\le100`$.

| $`\Omega`$ | 6 | 7 | 8 | 10 | 12 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Upper bound for $`H_\Omega(t)`$ | 0.382 | 0.087 | 0.047 | 0.043 | 0.039 |

The [supplemental verifier](../scripts/check_tilted_frequency_seed.py) uses the degree-1152 or higher disk polynomials for right endpoint 86 from the [finite inversion verifier](../scripts/check_critical_right_finite.py), the positive real transform upper grid computed at spacing at most $`1/16`$, and the [tail bound at cutoff 35](tilted-fourier-tail.md).

## The initial strips

Partition $`[65,77]`$ into half-unit intervals with centers $`t`$ and partition $`[\Omega,35]`$ into unit frequency intervals with centers $`y`$. Using the same five parameter samples and the same disk polynomial and parameter interpolation errors as in the finite inversion, enclose $`M(t)`$, $`M(t-1/2)`$ and $`M(t+1/2)`$. Convexity gives
```math
 2\log\frac{M(t)}{M(t-1/2)}\le K'(t)\le 2\log\frac{M(t+1/2)}{M(t)} .
```
Enclose these bounds in $`[l,h]`$ and put $`x=(l+h)/2`$. For the analytic function
```math
 F(w)=\frac{e^{-xw}M(t+iy+w)}{M(t)}
```
an upper bound $`D`$ for its modulus on $`|w|\le3`$ follows by convexity from the real transform bounds at $`t\pm3`$ and the lower bound on $`M(t)`$. Let $`r=0.9`$, $`b=0.56`$, $`m=48`$. Evaluate $`F`$ at all $`m`$ roots of $`w^m=r^m`$ and let $`P`$ bound their absolute values uniformly over the critical parameter bracket. Each rectangle of tilt and frequency displacements lies in $`|w|\le b`$ because $`(1/4)^2+(1/2)^2<b^2`$.

Writing $`F(w)=\sum c_kw^k`$, the discrete Fourier coefficient of index $`j<m`$ on the sampled circle is $`\sum_{n\ge0}c_{j+mn}r^{j+mn}`$ and has modulus at most $`P`$. Cauchy's estimate $`|c_k|\le D/3^k`$ bounds the aliases. Summing for $`|w|\le b`$ gives
```math
 |F(w)|\le\frac{P}{1-b/r}
 +\frac{D(r/3)^m}{(1-(r/3)^m)(1-b/3)}
 +\frac{D(b/3)^m}{1-b/3}.
```
For $`u=\Re w`$, convexity gives $`M(t+u)\ge M(t)e^{K'(t)u}`$. Thus multiplication by $`e^{(h-l)/8}`$ converts the displayed bound to a normalized modulus bound. Integrate its frequency weight exactly on each unit cell. Adding the earlier bound on $`H_{35}`$ for each quarter-tilt cell proves the table on $`[65,77]`$.

## Stopping the contour recursion

First, uniformly for $`0\le s\le65`$ and $`k=0,1,2`$,
```math
 \int_0^\infty y^k\frac{|M(s+iy)|}{M(s)}\,dy<2(10^5)^{k+1}.
```
Use modulus one below $`10^5`$. Above it apply the [three-lines bound](tilted-fourier-tail.md#frequency-moments-for-the-smaller-tilts) with strip endpoint 75 and $`M(s)\ge1`$. Its exponential slope is at least $`0.028(1-65/75)`$. The program integrates the exponential majorant explicitly. The same argument on a wider strip gives a finite uniform bound on $`H_\Omega`$ on the full compact range $`[65,100]`$.

For $`77\le t\le100`$ deform the [split contour](tilted-fourier-tail.md#repeated-contour-substitutions). The large child has tilt $`s=t(1-u)`$, where $`0\le u\le1/2`$. The additional phase ratio has modulus at most one at all frequencies because every horizontal abscissa is at least $`77/2>2(a-1)`$. Put $`\rho=(1+(\Omega/t)^2)^{-6}`$. If $`B=\sup_{65\le s\le100}H_\Omega(s)`$, the integrated contour identity gives
```math
 H_\Omega(t)\le V(t)+\rho\left(B+2(10^5)^3\Pr_t(s<65)\right).
```
Here the probability uses the normalized real posterior split law. Its total mass is one. For the vertical contribution use the previous moment estimate at $`t/2`$ and the convolution inequality from the same contour proof,
```math
 V(t)\le8(4/3)^6\cdot4(10^5)^3
       \exp\{-(\log2-\mu_a)t+2K(t/2)-K(t)\}.
```
For the escape probability sum the positive posterior split weights on the 256 equal subintervals of $`[0,1/2]`$ that can meet $`s<65`$. Take the beta-12 density bound, the upper real transform bounds for the two children and the lower real transform bound for $`M(t)`$ from the previous tail proof. In the integrand restricted to $`s<65`$ use $`K(65)`$ as an additional upper bound for $`K(s)`$.

On every quarter-tilt interval the verifier checks $`V(t)+2\rho(10^5)^3\Pr_t(s<65)<(1-\rho)L`$ for the corresponding table entry $`L`$. The error has a uniform strict margin and $`\sup\rho<1`$. Taking the supremum in the inequality and using the result on $`[65,77]`$ gives $`B<L`$.
