# Detecting the first loss of log-concavity from the total rank decrease

**Research note · 8 December 2026.** Proposed proof awaiting independent review. The [local transition](beta-transition.md) produces a singularity in a statistic of the entire distribution. Any earlier failure forces another singularity below it. We cannot yet exclude that possibility.

Let $`Y_a=\mu_a X_a`$ be the centered binary beta-split limit in entropy units and write $`f_a`$ for the density of $`Z_a=48Y_a`$. Put
```math
 L(a,x)=(\log f_a)''(x),\qquad
 A(a)=48\int_{\mathbb R}[L(a,x)]_+\,dx,\qquad [z]_+=\max(z,0).
```
The factor 48 converts the integral to the scale of $`-Y_a`$ by the chain rule. This is the [limit of the total downward variation of the ranks](entropy-ranks.md#how-much-does-the-rank-sequence-decrease), also the monotone limit of the [deletion statistics](rank-deletion.md). Global log-concavity is equivalent to $`A=0`$.

The [full split response](split-response.md) gives two necessary alternatives for an earlier singularity and a geometric bound for truncating the sum over generations.

## The first singularity in either direction

**Theorem.** On $`0<a<\infty`$, $`A`$ is continuously differentiable and locally semiconvex. The set $`S`$ of parameters at which it has no smooth neighborhood is locally finite. Let $`[l,r]\cap(0,\infty)`$ be the component of $`\{A=0\}`$ containing 1. Then
```math
 r=\min(S\cap(1,\infty))\le a_*,
 \qquad l=\sup(\{0\}\cup(S\cap(0,1))).
```
Moreover $`a_*\in S`$ unconditionally. Consequently
```math
 \boxed{\quad\{a>0:A(a)>0\}=(a_*,\infty)
 \quad\Longleftrightarrow\quad A\in C^\infty((0,a_*)) .\quad}
```
In particular we need only exclude an earlier loss of smoothness. We do not require all contacts to be transverse or all curvature zeros to be simple.

**Proof.** On each compact positive parameter interval the [left](beta-left-curvature.md) and [right](beta-right-curvature.md) tail estimates allow the integral to be restricted to a common compact interval. The [parameter estimates](parameter-count.md) give joint smoothness there. For each parameter the zeros of $`L`$ are finite by spatial analyticity and strict tail signs. Thus dominated convergence gives the continuous derivative
```math
 A'(a)=48\int_{\{L(a,x)>0\}}\partial_a L(a,x)\,dx .
```
Adding the same sufficiently large multiple of $`a^2`$ to both $`L`$ and zero gives two functions convex in $`a`$ for every position in the compact interval. Taking their maximum and integrating gives semiconvexity.

Fix $`b>0`$. The [local root construction](transition-branches.md#quasianalytic-root-branches) applies to every spatial zero at $`b`$, including odd-order zeros and zeros next to positive curvature. On each side take a common power $`a=b\pm t^q`$ for all these disks. The real zeros have fixed ordering and multiplicities for small $`t>0`$ and extend smoothly in $`t`$ to zero. No further zeros occur by compactness. The signs between successive zeros are fixed. With $`s=f_a'/f_a`$ we therefore have on this side
```math
 A(a)=48\sum_{(u,v)}\big(s(a,v)-s(a,u)\big)
```
over the positive intervals. This expression extends smoothly in $`t`$ to zero. In particular $`A`$ is smooth in $`a`$ on both punctured sides. This proves local finiteness of $`S`$.

The [neighborhood of 1](beta-right-curvature.md) gives $`l<1<r`$, and [failure above the local threshold](beta-transition.md) gives $`r\le a_*`$. At either positive endpoint of this component there is an adjacent open interval of failures by [finiteness of transitions](parameter-count.md). On that side the [opening orders](transition-branches.md#contacts-and-opening-orders) give
```math
 A(a)\sim C|a-b|^\gamma,\qquad C>0,\quad \gamma\in\mathbb Q_{>0}.
```
On the other side the function is zero. Smoothness would force vanishing faster than every power by Taylor's theorem. Thus each positive endpoint belongs to $`S`$, whereas the interior of the component is disjoint from $`S`$. This proves the endpoint formulas. The equivalence follows by continuity at $`a_*`$ and failure above it. A zero of $`A`$ isolated between two failure intervals need not give such a one-sided argument.

## A singularity that other spatial regions cannot cancel

**Theorem.** Without any assumption on the sign of the curvature outside the [certified window](beta-window.md),
```math
 \liminf_{h\downarrow0}
 \frac{A(a_*+h)-A(a_*)-hA'(a_*)}{h^{3/2}}
 \ \ge K_*>0.037193 .
 \tag{1}
```
The same lower bound holds for the symmetric second difference divided by $`h^{3/2}`$. In particular $`A`$ has no second derivative at $`a_*`$ and its derivative is not Hölder continuous there with any exponent greater than $`1/2`$.

**Proof.** Write $`g=\pi f_a`$ and $`D=gg''-(g')^2`$. At the certified contact $`D=D_x=0`$ and
```math
 d=L_a=\frac{\partial_a D}{g^2}>0,\qquad
 c=\tfrac12 L_{xx}=\frac{D_{xx}}{2g^2}<0 ,
```
where the subscript on $`L`$ here denotes differentiation. In a fixed sufficiently small interval about $`x_*`$, the positive set at $`a_*+h`$ is contained in $`|x-x_*|\le C\sqrt h`$ by the quadratic upper bound at the contact and bounded parameter derivative. There is no positive curvature in this interval at $`a_*`$ or just to its left. Uniformly on bounded $`y`$-sets,
```math
 h^{-1} L(a_*+h,x_*+\sqrt h\,y)\longrightarrow d+c y^2 .
```
Thus this interval contributes $`K_*h^{3/2}+o(h^{3/2})`$ to $`A(a_*+h)`$, with zero value and derivative at $`a_*`$. The coefficient is
```math
 K_*=48\int_{\mathbb R}[d+c y^2]_+\,dy
 =64\,\frac{\partial_a D}{g^2}\sqrt{\frac{-2\partial_a D}{D_{xx}}}.
```
The [transition verifier](../scripts/check_beta_transition.py) evaluates all three quantities on the entire certified parameter and position bracket. The [interval checks](../results/beta-transition.txt) give
```math
 0.0007979 < d<0.0007981,\qquad 0.037193 < K_*<0.037195 .
```
The complementary integral is also continuously differentiable and locally semiconvex by the same argument as above. Hence its value at either displacement lies above its tangent line up to an error bounded by a constant times $`h^2`$. This proves both lower bounds and the remaining assertion $`a_*\in S`$. The [global critical proof](critical-saddle.md) now gives $`A(a_*)=A'(a_*)=0`$ and the unique contact. Uniform tail signs and compactness keep curvature strictly negative outside the contact neighborhood for all sufficiently small parameter displacements. Hence the complementary integral vanishes there. In particular $`A(a_*+h)\sim K_* h^{3/2}`$ and $`A(a_*-h)=0`$ for small $`h>0`$.

## A general formula for the symmetric difference

On the common compact spatial interval $`I`$ near any $`b>0`$, Taylor expansion in $`a`$ and the Lipschitz bound for the positive part give
```math
 A(b+h)+A(b-h)-2A(b)
 =48\int_I [h|\partial_a L(b,x)|-|L(b,x)|]_+\,dx+O(h^2)
```
for $`h>0`$. This uses the identity $`[p+q]_++[p-q]_+-2[p]_+=[|q|-|p|]_+`$. Every contribution of order strictly below two has the same sign.

For example, at a zero $`x_0`$ write $`L(b,x_0+z)\sim c z^m`$ and $`\partial_a L(b,x_0+z)\sim d z^k`$ with nonzero coefficients. If $`k<m`$, the local integral on the right before multiplication by 48 is asymptotic to
```math
 \frac{2(m-k)}{(k+1)(m+1)}
 |d|^{(m+1)/(m-k)}|c|^{-(k+1)/(m-k)}
 h^{(m+1)/(m-k)} .
```
Indeed the integrand vanishes outside $`|z|\le C h^{1/(m-k)}`$ in a small fixed neighborhood. Rescale by this power of $`h`$ and integrate the limiting positive part of $`|d|\,|y|^k-|c|\,|y|^m`$. If $`k\ge m`$ or the derivative germ is zero, the local integral vanishes for small $`h`$. The $`O(h^2)`$ error in the symmetric difference prevents conclusions about higher orders from this formula alone.

## Why the structural information still permits more than one transition

Consider the auxiliary family of densities proportional to
```math
 \exp\!\left(-x^4/12+\tau(a)x^2/2\right),\qquad
 \tau(a)=\frac{(a-a_*)(a-3)(a-4)}{(a_*-3)(a_*-4)} .
```
The normalizing integral is finite and real analytic locally in $`a`$ by quartic domination. Its log curvature is $`\tau(a)-x^2`$. It is strictly negative near parameter 1, strictly negative in the tails uniformly on compact parameter intervals, and has a transverse quadratic contact at $`a_*`$ with $`\tau'(a_*)=1`$. Every larger parameter fails. Yet the failure set is $`(3,4)\cup(a_*,\infty)`$. Replacing the two earlier roots by any even number of ordered distinct roots in $`(1,12)`$ and normalizing the product at $`a_*`$ gives arbitrarily many earlier intervals.

These examples do not satisfy the beta split equation. They show why local finiteness, regularity and a transverse contact with one-sided failure do not settle uniqueness. Even a termwise sign argument for the split recursion encounters an obstruction at the known contact, where the [root and descendant responses](root-response.md) have opposite signs.
