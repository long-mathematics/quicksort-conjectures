# An explicit score exclusion at the critical beta endpoint

**Research note · 8 December 2026.** Proposed proof awaiting independent review. Let $`f`$ be the density of the [critical endpoint law](beta-zero.md) $`Y_0`$. Put $`h=f*\varphi_s`$ for Gaussian variance $`s\ge0`$, taking $`h=f`$ for $`s=0`$. For $`0<u<1`$ write $`v=1-u`$, $`H=H(u)=-u\log u-v\log v`$, and let $`g_u`$ be the density of
```math
 uY_0^{(1)}+vY_0^{(2)}-H+\sqrt s\,G,
```
where the copies and standard Gaussian are independent. Equivalently $`g_u`$ is the density of $`uA+vB-H+\sqrt{2suv}\,G`$ where $`A,B`$ are independent with common density $`h`$. Write $`r=(\log h)'`$.

**Claim.** Suppose $`h`$ is log-concave.

* If $`s=0`$ then $`r(y)\le-2`$ implies $`r'(y)<0`$.
* If $`s>0`$, there can be no zero-curvature contact $`r'(y)=0`$ with $`T=-r(y)>0`$, $`R=T\sqrt s\le1`$ and
```math
 (T-2)H(R^2/10)>R^2 .
```
In particular, for each $`\epsilon>0`$ this excludes all such contacts with $`T\ge2+\epsilon`$ and sufficiently small $`T\sqrt s`$. For $`0<R\le1`$ the simpler condition $`T\ge5.1`$ suffices, since $`H(x)/x`$ decreases and $`H(1/10)>1/3.1`$.

The claim uses log-concavity at the tested smoothing variance. In particular it applies at the last variance in the [Gaussian criterion](gaussian-criterion.md). It leaves a range of right scores and the other side of the density unresolved.

## The differentiated stationary equation

Put $`d=\pi^2/6`$ and $`\nu(du)=du/(2uv)`$. The endpoint equation and Gaussian convolution give
```math
 d h'(y)=\int_0^1 [g_u(y)-h(y)]\,\nu(du),\qquad
 d h(y) r'(y)=\int_0^1 [g_u'(y)-r(y)g_u(y)]\,\nu(du).
```
For the second equation differentiate the first and subtract $`r(y)`$ times the first. The differentiation is justified by the same translation and dilation bounds used in [the proof of endpoint positivity](beta-zero.md#strict-positivity-at-the-endpoint), applied also to the first derivative. With $`u\le1/2`$ the uniform error in either derivative comparison of order zero or one is $`O(u+H(u))`$ before smoothing and hence also afterwards.

It suffices to prove
```math
 g_u'(y)/g_u(y)<-T,\qquad 0<u<1/2.
 \tag{1}
```
Symmetry covers the other half, and the single balanced split has zero measure.

## A comparison of scores under convolution

For two densities $`p,q`$ say that $`p\preceq q`$ if
```math
 p(x)q(y)\ge p(y)q(x)\qquad(x<y).
```
This is likelihood-ratio order and allows the upper density to have a left cutoff. It is preserved by common positive scaling, translation, and multiplication of both densities by the same positive function followed by normalization. Where both densities are positive and differentiable it implies $`(\log p)'\le(\log q)'`$.

If $`k`$ is log-concave, then $`p*k\preceq q*k`$. Indeed the difference of products in the defining inequality for the convolutions is the integral over $`b<c`$ of
```math
 [p(b)q(c)-p(c)q(b)]
 [k(x-b)k(y-c)-k(x-c)k(y-b)]\,db\,dc .
```
Both brackets are nonnegative, the second by log-concavity since the first pair of arguments has the same sum and is less spread apart. This remains valid for zero values by the interval support property. One may thus replace independent summands one at a time by larger ones in this order, provided the other summands have log-concave densities. In our use, first replace one child using the other, then the second using the replacement, then convolve both sides with the Gaussian.

At $`r(y)=-T<0`$ log-concavity gives
```math
 \mathcal L(A-y)\preceq\operatorname{Exp}(T)
```
in density notation, where the rate is $`T`$. In fact the ratio of the exponential density to $`h(y+x)`$ is zero on $`x<0`$ and nondecreasing for $`x>0`$.

## Exponential comparison for both children

Replace both centered children by these exponentials. Tilt their scaled sum plus the independent Gaussian by $`e^{T x}`$ and then multiply the variable by $`T`$. The two tilted, scaled summands now have exponential rates
```math
 \alpha=u/v,\qquad \beta=v/u .
```
The Gaussian contribution has variance $`\tau=2uvR^2`$ and mean $`\tau`$ (set $`R=0`$ if $`s=0`$). By score comparison (1) follows if the density of the sum of these two exponentials and a centered Gaussian of variance $`\tau`$ is strictly decreasing at
```math
 w=TH-\tau .
```

With no Gaussian, the density on the positive axis is a positive constant times $`e^{-\alpha w}-e^{-\beta w}`$. With a Gaussian it is the same constant times $`V_\alpha(w)-V_\beta(w)`$, where
```math
 V_b(w)=e^{-bw+b^2\tau/2}\Phi(w/\sqrt\tau-b\sqrt\tau)
```
and $`\Phi`$ is the standard normal distribution function. Since $`V_b'=-bV_b+\varphi_\tau`$ and the normal distribution function decreases in $`b`$, a sufficient condition for a strictly negative derivative is
```math
 (\beta-\alpha)\left(w-\tfrac12(\alpha+\beta)\tau\right)>\log(\beta/\alpha).
```
The same condition works at $`\tau=0`$ by direct differentiation. As $`\tau(1+(\alpha+\beta)/2)=R^2`$, this becomes
```math
 TH-R^2>\frac{2uv\log(v/u)}{v-u}.
 \tag{2}
```
The right side is strictly less than $`2H`$. Indeed
```math
 (v-u)H-uv\log(v/u)=u^2\log u-v^2\log v>0
```
since this last function has second derivative $`2\log(u/v)<0`$ and vanishes at both ends of $`[0,1/2]`$. This proves the unsmoothed claim and proves (1) for $`s>0`$ whenever $`u\ge R^2/10`$ under the claimed hypotheses.

## A sharper comparison for very small children

Suppose $`s>0`$ and $`r'(y)=0`$. Since $`r'\le0`$ everywhere we have $`r''(y)=0`$. Under the posterior law proportional to $`f(x)e^{-(x-y)^2/(2s)}\,dx`$ the variable $`Z=(x-m)/\sqrt s`$ therefore satisfies
```math
 \mathbb E Z=\mathbb E Z^3=0,\qquad \mathbb E Z^2=1,
 \qquad m=y-sT ,
```
by the conditional-moment identities. Write $`M(t)=\mathbb E e^{tZ}`$. We have $`M''(t)\ge M(t)`$ since
```math
 (z^2-1)(e^{tz}-\cosh t-z\sinh t)\ge0
```
by convexity in $`z`$ and the chord between $`-1,1`$. On taking expectations the two subtracted terms vanish by the moment equalities. Thus $`M'(t)\cosh t-M(t)\sinh t`$ is nondecreasing and vanishes at zero, so $`M'/M\le\tanh t`$ on $`t\le0`$.

Define
```math
 P(t)=
 \begin{cases}
 e^{-t^2/2}\cosh t,&t<0,\\
 1,&t\ge0.
 \end{cases}
```
This is log-concave, with continuous logarithmic derivative satisfying
```math
 0\le(\log P)'(t)\le(-t)_+^3/3
```
by $`x-\tanh x=\int_0^x\tanh^2 v\,dv\le x^3/3`$ for $`x\ge0`$. Now
```math
 \frac{h(y+\sqrt s\,t)}{h(y)}=e^{-Rt-t^2/2}M(t).
```
For negative $`t`$ use $`M'/M\le\tanh t`$, and for positive $`t`$ use log-concavity of $`h`$. Together they show that $`(B-y)/\sqrt s`$ is below the density proportional to $`e^{-Rt}P(t)`$ in likelihood-ratio order.

Take $`0<u<R^2/10`$. Use the ordinary exponential comparison for $`(A-y)/\sqrt s`$ and this sharper comparison for $`(B-y)/\sqrt s`$. Work in units of $`\sqrt s`$ and tilt the sum by $`e^{Rx}`$. Independent tilting leaves the small child with law $`E\sim\operatorname{Exp}(vR)`$, the large child with density proportional to $`q(z)=e^{-uRz}P(z)`$, and a Gaussian of mean $`2uvR`$ and variance $`2uv`$. Thus we need a strictly negative derivative of
```math
 D(z)=\mathbb E q(z-W),\qquad
 W=\frac uv E+\sqrt{\frac{2u}{v}}G
```
at $`z=(H/\sqrt s-2uvR)/v`$, with $`G`$ an independent standard normal. This argument is positive since $`TH>2uvR^2`$ by $`T>2`$, $`R\le1`$ and $`H\ge 2uv`$. It suffices to prove $`D'(0)<0`$ because $`D`$ is log-concave by convolution. To deduce the convolution property from the likelihood-ratio calculation above, observe that a log-concave density is below all its positive translates in this order. Convolving with another log-concave density preserves these comparisons, which give log-concavity of the convolution by the midpoint inequality.

Tilt the law of $`W`$ by $`e^{uRW}`$ and denote expectation by $`\mathbb E_*`$. Differentiation and the bound on $`(\log P)'`$ give
```math
 \frac{D'(0)}{\mathbb E e^{uRW}}
 \le -uR\,\mathbb E_*P(-W)+\tfrac13\mathbb E_* (W_+)^3.
 \tag{3}
```
Under this tilt $`W`$ is the sum of an exponential of mean $`u/((v-u)R)`$ and an independent Gaussian of mean $`2u^2R/v`$ and variance $`2u/v`$. In units of $`\sqrt u`$ these two means are respectively at most $`0.4`$ and $`0.071`$ and the Gaussian standard deviation is at most $`1.5`$, by $`u<R^2/10\le1/10`$. Hence $`W_+/\sqrt u`$ is stochastically bounded by
```math
 J=0.4E_1+0.071+1.5 G_+
```
with $`E_1`$ an independent unit exponential. Expanding the powers with $`\mathbb E G_+=1/\sqrt{2\pi}`$, $`\mathbb E G_+^2=1/2`$ and $`\mathbb E G_+^3=\sqrt{2/\pi}`$ gives $`\mathbb E J^2<2.2`$ and $`\mathbb E J^3<5.6`$. Since $`P(-W)\ge1-W_+^2/2`$, the right side of (3) is at most
```math
 uR\left[-1+1.1u+\frac{5.6\sqrt u}{3R}\right]<0 .
```
This proves (1) also on the remaining range, completing the proof.

## Consequence for small positive parameters

There exists $`a_0>0`$ such that the following holds for $`0\le a\le a_0`$ in the same entropy normalization $`Y_a=\mu_a X_a`$ for positive parameters. If $`h=f_a*\varphi_s`$ is globally log-concave, $`s\ge0`$, it has strictly negative log curvature at every point with
```math
 T=-(\log h)'(y)\ge5.1,\qquad T\sqrt s\le1 .
```
For $`s=0`$ alone one can replace 5.1 by 2.

Indeed, if a sequence of counterexamples had parameters tending to zero, the contact positions would stay bounded. For positive variances this follows from the uniform compactness proof in the [Gaussian criterion](gaussian-criterion.md#why-a-zero-third-moment-can-be-required). For zero variance it follows from the uniform [left](beta-left-zero.md) and [right](beta-right-curvature.md) tail theorems. The variances are bounded by the displayed constraints. Take a subsequence along which positions and variances converge. By the [uniform derivative convergence at zero](beta-zero.md), the smoothed densities and their first two derivatives converge locally uniformly to their endpoint counterparts, also when the limiting variance is zero. Indeed convolution contracts the supremum norm, and the endpoint derivatives are bounded and uniformly continuous. Global log-concavity passes to the limit, as do the score bounds and equality of log curvature to zero by positivity. This contradicts the endpoint result. The same reasoning proves the assertion restricted to zero variance.
