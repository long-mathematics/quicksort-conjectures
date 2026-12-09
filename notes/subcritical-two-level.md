# Loss and return of log-concavity with two split parameters

Use a symmetric beta split of parameter $`\alpha`$ at the root and parameter $`\beta`$ at every descendant. All nodes have their usual centered entropy toll. There is a path along which **both parameters strictly increase below $`a_*`$, the variance strictly decreases, and the density loses and returns to global log-concavity**. Its starting and ending laws are homogeneous. The curvature near the known contact crosses zero exactly twice along the path.

Write $`s=1-t`$ for $`0\le t\le1`$ and take

```math
 \alpha=a_*-\epsilon(1+8s),\qquad
 \beta=a_*-\epsilon(1+8s^2).
```

The assertions hold for every sufficiently small $`\epsilon>0`$. At $`t=0,1`$ the two parameters agree, first at $`a_*-9\epsilon`$ and then at $`a_*-\epsilon`$. Both belong to the [certified interval of strictly negative log curvature](critical-saddle.md) when $`\epsilon`$ is sufficiently small.

### The local curvature crossings

Use the [two-parameter root calculation](root-response.md). In its spatial units the law is that of

```math
 48(\mu_\alpha-H(U))+U Z_{\beta,1}+(1-U)Z_{\beta,2},
 \qquad U\sim\mathrm{Beta}(\alpha,\alpha).
```

The children are independent copies of the homogeneous law in the same units, independent of the split. Let $`L`$ denote the log curvature. At $`(a_*,a_*,x_*)`$, put $`A=\partial_\alpha L`$, $`B=\partial_\beta L`$ and $`d=A+B`$. The verified bounds are $`-0.001601<A<-0.001599`$ and $`0.0007979<d<0.0007981`$. Also $`L=L_x=0`$ and $`L_{xx}<0`$ there.

On a fixed small interval around $`x_*`$, the curvature has a unique interior maximum $`M(\alpha,\beta)`$ for nearby parameters. Indeed $`L_{xx}<0`$ persists throughout a sufficiently small interval, and the implicit function theorem continues the critical point. The derivatives of $`M`$ at the original contact are $`A,B`$ since $`L_x=0`$. Along the path,

```math
 M/\epsilon\longrightarrow g(s)=-d-8As-8Bs^2
 \qquad\text{in }C^1([0,1]).
```

This follows by the first-order expansion of $`M`$ and continuity of its two partial derivatives. The quadratic is strictly concave, with $`g(0)=-d`$, $`g(1)=-9d`$ and $`g(1/2)=-2A-3d>0.0008036`$. It has two simple interior zeros. Uniform convergence bounds the signs away from the zeros, and uniform derivative convergence gives strict monotonicity on small neighborhoods of each. Thus $`M`$ has exactly two simple crossings. The log curvature at the fixed position $`x_*`$ also has the same first-order expansion, so it is positive at $`t=1/2`$. This proves failure of global log-concavity between the two globally log-concave endpoint laws.

At the second crossing in increasing $`t`$, write $`b`$ for the crossing time and $`x_b`$ for the curvature maximum. Set $`p=-\partial_t L(b,x_b)>0`$, $`k=-L_{xx}(b,x_b)>0`$. For $`t<b`$ near $`b`$ let $`D_{\rm loc}(t)`$ be the largest increase in score within the fixed small interval. It is the integral of $`L`$ between its two simple zeros there. Those zeros have positions $`x_b\pm\sqrt{2p(b-t)/k}+o(\sqrt{b-t})`$ by Taylor expansion. Integrating the limiting quadratic, then differentiating the integral using its zero endpoint values, gives

```math
 D_{\rm loc}(t)\sim\frac43 p\sqrt{2p/k}\,(b-t)^{3/2},\qquad
 -\frac{D_{\rm loc}'(t)}{D_{\rm loc}(t)}\sim\frac{3}{2(b-t)}.
```

Thus the normalized adverse response has a nonintegrable positive pole for this local score increase. The two crossing times describe the curvature on the chosen spatial interval. The global shape at other off-diagonal times would require control outside that interval.

### The variance along the path

In entropy units let $`V(a)`$ be the homogeneous variance, and $`q(a)=\mathbb E_a[U^2+(1-U)^2]`$. Conditioning on the root split gives the two-level variance

```math
 (1-q(\alpha))V(\alpha)+q(\alpha)V(\beta).
```

Indeed the first term is the variance of the centered root toll. The factor 48 in the density calculation simply multiplies the variance by $`48^2`$. On the diagonal the two partial derivatives are $`(1-q)V'`$ and $`qV'`$, both strictly negative by [the variance formula](mass-response.md#the-variance-is-strictly-completely-monotone). They stay negative on a neighborhood of $`(a_*,a_*)`$. The path lies in that neighborhood for sufficiently small $`\epsilon`$ and $`d\alpha/dt=8\epsilon>0`$, $`d\beta/dt=16\epsilon(1-t)\ge0`$. Its variance decreases strictly throughout. A proof of integrability for the homogeneous family must therefore use additional information about how the parameters at different levels vary together.

### Arbitrarily many returns as the two parameters approach the diagonal

In fact there is one increasing path with infinitely many distinct intervals of failure below the homogeneous threshold. Put $`u=a_*-\alpha`$ and, for all sufficiently small $`u>0`$, set
```math
 \beta=a_*-u h(\log u),\qquad h(v)=1-\tfrac12\sin^2(v/2).
```
Follow the path as $`u`$ decreases to zero. Both parameters strictly increase because $`h+h'\ge1/2-1/4>0`$. Their difference tends to zero and the variance strictly decreases by the partial derivative bounds above. When $`\log u`$ is an even multiple of $`\pi`$, the parameters coincide and the density is globally log-concave. At each intervening odd multiple $`h=1/2`$, and the curvature at the fixed position $`x_*`$ is
```math
 u(-A-B/2)+o(u)=u(-A-d)/2+o(u)>0
```
for all sufficiently small $`u`$, since $`(-A-d)/2>0.0004004`$. Each of these strict failures persists on an open interval, and between successive ones lies a globally log-concave parameter pair. Both split parameters are below $`a_*`$ throughout the path. In fact each sufficiently late period gives two simple local crossings. Set $`u=\eta e^v`$ for $`0\le v\le2\pi`$ and $`\log\eta`$ an even multiple of $`\pi`$. Then $`M/u`$ converges in $`C^1`$ to $`-A-Bh(v)`$ as $`\eta\to0`$, by continuity of the two partial derivatives of $`M`$ and the chain rule. Its two zeros are simple since $`-A/B\in(0.667,0.668)`$ by the [root parameter certificate](root-response.md). The second local crossing in the direction of increasing parameters consequently has the same positive pole of residue $`3/2`$ computed above.

The path is real analytic for $`u>0`$. If a smooth parameterization through the limiting pair is desired, take $`u=e^{1/t}`$ for $`t<0`$ and assign $`(a_*,a_*)`$ at $`t=0`$. All derivatives of the coordinate differences from $`a_*`$ then tend to zero, since differentiating costs only powers of $`1/t`$ multiplying $`e^{1/t}`$ and bounded trigonometric factors.

A smooth path also gives open intervals of strict global log-concavity between failures. Choose a smooth $`2\pi`$-periodic $`H`$ with values in $`[1/2,1]`$ which equals 1 on an interval around zero and $`1/2`$ on an interval around $`\pi`$. Take $`h(v)=H(v/K)`$ with $`K>2\|H'\|_\infty`$. Again $`h+h'>0`$. On each plateau at 1 the path follows the strictly log-concave part of the diagonal, and on each sufficiently late plateau at $`1/2`$ it has positive curvature at $`x_*`$ by the same expansion. The construction concerns a variable root parameter relative to the descendants. Counting the transitions on the homogeneous diagonal remains open.
