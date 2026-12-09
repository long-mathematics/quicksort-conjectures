# An upward derivative jump at every nonmedian interior Quickselect rank

Let $`J(t)`$ be the sum of the retained interval lengths in QuickQuant at target $`t`$. The total normalized comparison count is $`1+J(t)`$. Write $`f_t`$ for the continuous density of $`J(t)`$, for $`0<t<1`$.

**Theorem.** On $`0<x<1`$, the derivative of $`f_t`$ is continuous except at $`x=t`$ and $`x=1-t`$. The jump in the derivative (right minus left) at either distinct point $`b`$ is $`c/b`$, where
```math
 c=\int_0^1 \mathbb E[(2-w+J(w))^{-2}]\,dw>0 .
```
For $`t=1/2`$ the two contributions coincide, giving a jump $`4c`$ at the support endpoint. For every interior $`t\ne1/2`$, the jump at $`b=\max(t,1-t)`$ lies strictly inside the positive support, so $`f_t`$ fails global log-concavity. Unimodality and log-concavity at the median remain separate questions.

The [earlier two-pivot argument](quickselect-dickman-factor.md#appendix-an-upward-corner-rules-out-global-log-concavity) proves the interior obstruction for $`1/3<t<1/2`$ and its reflection. To include small target ranks one must account for arbitrarily long initial runs as $`t`$ approaches zero. The proof uses only the boundedness, continuity and positivity of the densities established by Fill and Hung, independently of the Dickman factorization. [Fill and Hung, Theorems 3.1, 4.4 and 7.1](https://arxiv.org/pdf/2109.14749)

## Density from an initial run

First consider paths on which exactly $`k\ge1`$ consecutive pivots exceed $`t`$, and the next pivot falls below $`t`$. Denote the first pivots by $`1>r_1>\cdots>r_k>t>l>0`$. Their joint subprobability element is
```math
 \frac{dr_1\cdots dr_k\,dl}{r_1\cdots r_k}.
```
The first pivot has uniform density one, and each subsequent pivot is uniform on the interval remaining after its predecessor. On any path with $`J(t)=x<1`$, only finitely many pivots can lie on the initial side, since each such pivot contributes a length at least $`t`$ (at least $`1-t`$ for a run on the opposite side).

Set $`s=r_k-l,\ w=(t-l)/s,\ d_i=r_i-r_{i+1}`$ for $`1\le i<k`$. Then $`r_j=t+(1-w)s+\sum_{i=j}^{k-1} d_i`$, and the absolute Jacobian is $`s`$. The remaining interval is an affine copy of the original one with target $`w`$. With an independent future pivot process, conditional on $`w`$ write
```math
 A=1+k(1-w)+J(w),\qquad J(t)=kt+A s+\sum_{i=1}^{k-1}i d_i.
```
All variables $`s,d_i`$ are positive. The cutoff $`l>0`$ gives $`s<t/w`$, and $`r_1<1`$ holds automatically at any cost $`x<1`$, since $`r_1\le x`$.

Let $`y=x-kt>0`$. For each fixed $`w,A`$, eliminate $`s`$ using the cost variable, and set $`v_i=i d_i/y`$ for $`1\le i<k`$, $`v_0=1-\sum_{i=1}^{k-1}v_i`$. The $`v_i`$ range over the unit simplex $`\Delta`$ in $`k-1`$ dimensions. For $`k=1`$ this is a singleton of unit integration mass and $`v_0=1`$. Put
```math
 R_j=t+(1-w)yv_0/A+y\sum_{i=j}^{k-1} v_i/i .
```
The density contribution for this run is zero for $`x\le kt`$. For $`kt<x<1`$ it equals
```math
 g_{k,t}(x)=\frac{y^k}{(k-1)!}
 \int_0^1\!\!\int_\Delta v_0\,
 \mathbb E\!\left[
 \frac{\mathbf 1_{\{A>y v_0w/t\}}}{A^2\prod_{j=1}^k R_j}
 \right]dv\,dw. \tag{1}
```
Indeed $`ds/dx=1/A`$ at fixed original gaps $`d_i`$, and the Jacobian from the $`d_i`$ contributes $`y^{k-1}/(k-1)!`$. The factor $`s=yv_0/A`$ accounts for the other power of $`y`$.

## Differentiation and the corner

For a fixed $`t,k`$, the factor multiplying $`y^k`$ in (1) is continuously differentiable for $`0<y<1-kt`$ and extends continuously with bounded first derivative to $`y=0`$. To see this, for $`0<w<1`$ integrate first in $`a=A`$. Its density is $`f_w(a-1-k(1-w))`$, continuous and bounded by 10, and vanishes for $`a\le1`$. The lower endpoint may be written as $`h(y)=\max(1/2,yv_0w/t)`$. On $`a\ge1/2`$ each $`R_j\ge t`$, and the kernel $`1/(a^2\prod R_j)`$ and its $`y`$-derivative are bounded by $`C_{t,k}/a^2`$. Differentiating in the moving endpoint adds the value of the integrand there times $`-h'(y)`$. Its absolute value is bounded by $`C_{t,k}`$. This term is continuous even where the maximum defining $`h`$ switches, since the density vanishes in a neighborhood of $`1/2`$. Dominated convergence applies first to the integral in $`a`$ and then to those in $`v,w`$. At $`y=0`$ the moving cutoff is inactive.

Thus each $`k\ge2`$ contribution remains continuously differentiable across its threshold $`kt`$, with value and derivative zero there. For $`k=1`$ its right derivative at $`t`$ is $`c/t`$, and its left derivative is zero. Reflect the construction to obtain $`g_{k,1-t}`$ for runs initially below $`t`$. The sum of the two families is locally finite on $`0<x<1`$ and gives $`f_t`$ there, by equality of densities and continuity. This also handles coincidences such as $`1-t=kt`$ with $`k\ge2`$.

When $`t\ne1/2`$, Fill and Hung's positivity theorem gives $`f_t(b)>0`$ at the larger threshold $`b`$. The right logarithmic derivative exceeds the left one by $`c/(b f_t(b))`$, which contradicts concavity of $`\log f_t`$. Translation by one carries the same obstruction to the total comparison cost.
