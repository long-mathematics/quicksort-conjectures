# How much must the split response cancel at an earlier singularity?

**Research note · 8 December 2026.** Proposed proof awaiting independent review. We separate the change in variance from the remaining response of the entire tree. The latter is a series with an explicit geometric error bound. We derive a necessary cancellation for any earlier failure that disappears by the known threshold. The [global sign at the threshold](critical-saddle.md) now rules out the first alternative in the original dichotomy.

## A dichotomy with a signed test

Fix a **constant** $`c>0`$, put $`Z_a=cY_a=c\mu_a X_a`$ and let $`f_a`$ be its density. Use $`V(a)=\mathrm{Var}(Z_a)`$. By the [variance formula](mass-response.md#the-variance-is-strictly-completely-monotone), $`V'(a)<0`$. Write
```math
 h=h_{a,s}=f_a*\varphi_s,\qquad L=L(a,s,y)=\partial_y^2\log h(y),
```
where $`\varphi_s`$ is centered Gaussian with variance $`s`$ and $`h_{a,0}=f_a`$. At a contact $`L=L_y=0`$ define the residual
```math
 \mathcal R=\partial_a L-\tfrac12 V'(a)L_{yy}.
 \tag{1}
```
For $`s>0`$ this is the parameter derivative when the **total variance** $`V(a)+s`$ is held fixed. Indeed $`\partial_s L=L_{yy}/2+L^2+(\partial_y\log h)L_y`$ by the heat equation. At $`s=0`$ use (1) directly. Below we express $`\mathcal R`$ using only expectations under the split recursion, without any derivative of the unknown law.

**Theorem.** If the [total rank decrease](transition-singularities.md) has any singularity in $`(0,a_*)`$, at least one of the following occurs.

1. At $`a_*`$ there is a positive last smoothing variance. Every contact at that variance has position above 72 in the scale $`c=48`$.
2. For **every** $`\gamma>0`$ there exist $`0<a<a_*`$ and $`s>0`$ such that $`h_{a,s}`$ is log-concave, has a curvature zero, and at **all** its curvature zeros simultaneously
```math
 \boxed{\quad
 \mathcal R=\tfrac12\left(|V'(a)|+\gamma s/a\right)L_{yy}.
 \quad} \tag{2}
```
At a quadratic contact the residual must oppose and strictly exceed the positive variance contribution in magnitude. At a higher-order contact it must vanish. Failure anywhere below 1 forces the second alternative with $`a<1`$, irrespective of the first alternative.

**Proof.** By the [first singularity theorem](transition-singularities.md), some parameter below $`a_*`$ fails. Let $`S(a)`$ be the least smoothing variance giving log-concavity. It is continuous and bounded on $`[0,a_*]`$ by the [Gaussian criterion](gaussian-criterion.md#why-a-zero-third-moment-can-be-required) and the uniform estimates through zero in [the endpoint](beta-zero.md), [left-tail](beta-left-zero.md) and [right-tail](beta-right-curvature.md) arguments. In detail, these estimates confine all zeros at positive smoothing variance to a common bounded set of positions and variances. A positive subsequential limit of last variances thus gives a zero at that variance for the limiting parameter. Conversely a strict violation at any smaller positive variance persists locally. This proves continuity, also at zero.

If $`S(a_*)>0`$ use the [left inversion and Gaussian comparison](critical-left-inversion.md) to get the first alternative. Otherwise maximize $`a^\gamma S(a)`$ on $`[0,a_*]`$. It vanishes at both ends and has a positive interior maximum $`M`$. For a failure below 1 use $`[0,1]`$ instead, since $`S(1)=0`$. At a maximizer $`a`$, set $`s=S(a)`$. For $`b`$ nearby, the variance $`M b^{-\gamma}`$ is at least $`S(b)`$. Thus for each contact $`y`$ the function $`b\mapsto L(b,M b^{-\gamma},y)`$ attains a maximum of zero at $`a`$. Differentiation gives $`\partial_a L=(\gamma s/a)L_{yy}/2`$. This proves (2), including at multiple or degenerate contacts. No derivative of $`S`$ is required. This is a signed version of the [weighted maximum argument](gaussian-criterion.md#three-equations-for-a-whole-parameter-interval).

In either alternative the leftmost contact must also satisfy the [split posterior inequalities](split-contact.md). For $`a\ge1`$ and positive spatial score the [tilted variance bounds](tilt-convolution.md#consequences-for-possible-contacts) apply after rescaling to entropy units. Either alternative alone witnesses failure by strict log curvature after positive Gaussian smoothing of a log-concave law.

## An expansion over every generation

Write $`U\sim\mathrm{Beta}(a,a)`$, $`W=1-U`$, $`H=-U\log U-W\log W`$ and
```math
 D=c(\mu_a-H)+U Z_1+W Z_2,\qquad
 \eta=\log(UW)-\mathbb E\log(UW).
```
The children are independent copies of $`Z_a`$ independent of the split. The distribution of $`D`$ is that of $`Z_a`$. For $`\phi(t)=\mathbb E e^{itZ_a}`$ define
```math
 \begin{aligned}
 (\mathcal T z)(t)&=\mathbb E e^{itc(\mu_a-H)}
       \left[z(tU)\phi(tW)+\phi(tU)z(tW)\right],\\  B(t)&=\mathbb E[(\eta+itc\mu_a')e^{itD}],\\  R(t)&=B(t)+V'(a)t^2\mathbb E[UW e^{itD}].
 \end{aligned}
```
Only the beta weight and the centering at the root are differentiated in $`B`$. The last term of $`R`$ removes the change of variance contributed at that split. Equivalently this is the source obtained by changing the Gaussian variance added at each split. A total Gaussian variance $`s`$ requires variance $`2UWs`$ at the parent in addition to the two scaled child noises. Holding total variance fixed gives $`ds/da=-V'(a)`$, producing precisely the correction in $`R`$ after factoring out the common Gaussian transform. Set $`r=(\log h)'(y)`$ and define the real functional on conjugate-symmetric transforms
```math
 \Pi z=\frac1{\pi h(y)}\Re\int_0^\infty
       (-it-r)^2 e^{-ity-st^2/2} z(t)\,dt .
```
The score $`r`$ is held fixed in this formula.

**Theorem.** At every contact,
```math
 \mathcal R=\sum_{n=0}^\infty \Pi\mathcal T^n R .
 \tag{3}
```
For $`s>0`$ and $`N\ge0`$ the absolute sum from $`n=N`$ on is at most
```math
 \frac{C_3 q_3^N}{\pi h(y)(1-q_3)}
 \left(\frac8{s^3}+\frac{2r^2}{s^2}\right),\qquad
 q_3=\mathbb E(U^3+W^3)=\frac{a+2}{2(2a+1)},
 \tag{4}
```
where one may take
```math
 C_3=\tfrac16\mathbb E[|\eta|\,|D|^3]
       +\tfrac12 c|\mu_a'| V(a)+|V'(a)|\,\mathbb E[UW|D|].
```
The rate $`q_3`$ is strictly smaller than the second-moment rate $`(a+1)/(2a+1)`$. At $`s=0`$ the absolute sum from $`N`$ on is still $`O_{a,y}(q_3^N)`$.

**Proof.** The [linearized split equation](gaussian-criterion.md#three-equations-for-a-whole-parameter-interval) is $`\dot\phi=B+\mathcal T\dot\phi`$. Put $`P(t)=-V'(a)t^2\phi(t)/2`$. Since $`1-U^2-W^2=2UW`$,
```math
 (I-\mathcal T)(\dot\phi-P)=B-(I-\mathcal T)P=R .
```
At the contact the first variation of log curvature in a smoothed density direction $`g`$ is $`(g''-2rg'+r^2 g)/h`$ because $`h''=r^2h`$. Thus $`\Pi\dot\phi=\partial_a L`$, and $`\Pi P=V'L_{yy}/2`$ by the heat identity.

The constant and linear coefficients of $`B`$ vanish by normalization and centering. The coefficient of $`t^2`$ is $`-(1-q_2)V'/2`$, where $`q_2=\mathbb E(U^2+W^2)`$. Indeed vary just the root, whose output variance is $`c^2\mathrm{Var}(H)+q_2 V`$ with child variance fixed, and differentiate the variance identity at the diagonal. Thus $`R`$ vanishes through order two. Taylor's inequality on the real line applied separately to its three summands gives $`|R(t)|\le C_3|t|^3`$. The same vanishing for $`\dot\phi-P`$ follows from the [small-frequency argument](mass-response.md#a-mass-biased-path) and local joint holomorphy there. In the norm $`\sup_{t\ne0}|z(t)|/|t|^3`$ the operator norm of $`\mathcal T`$ is at most $`q_3`$. Iteration now gives (3) for $`s>0`$. Integrating $`t^3(t^2+r^2)e^{-st^2/2}`$ gives (4).

For $`s=0`$ use $`|R(t)|\le C |t|^3 e^{-d|t|}`$ with some $`d>0`$. This follows at large frequencies by conditioning on the split and using the [exponential Fourier bound](split-shape.md#analyticity-and-strict-positivity) on both children. Select a path with independent retained fractions of law $`2u^3\,dP_a(u)/q_3`$, where $`P_a`$ denotes the beta probability measure. Write $`p_n`$ for the product of its first $`n`$ fractions, $`p_0=1`$, and $`w_i=p_{i-1}-p_i`$. Iteration expresses $`\mathcal T^n R`$ as $`q_3^n`$ times the expectation of $`p_n^{-3}R(tp_n)`$ multiplied by a phase of modulus one and the sibling factors $`\prod_{i=1}^n\phi(tw_i)`$. Bound only the largest mass $`M_n=\max(p_n,w_1,\ldots,w_n)`$ with exponential decay and use modulus at most one for the other sibling factors. This gives
```math
 |(\mathcal T^n R)(t)|\le C' q_3^n |t|^3 \mathbb E e^{-d'M_n |t|}.
```
All inverse moments of $`M_n`$ are bounded uniformly in $`n`$. In fact if $`M_n<\delta<1/(2m+2)`$ then $`n>m`$, and the first $`m`$ fractions must all exceed $`1-2\delta`$, an event of probability $`O_m(\delta^{am})`$. Take $`m`$ arbitrarily large. This proves the stated absolute convergence and justifies Fourier inversion at zero smoothing as well.

## Strict cancellation on an open parameter interval

One can remove the exception for higher-order zeros in (2) by differentiating the curvature in space. Suppose a failure at $`a_0`$ is followed by log-concavity at some $`b\le a_*`$ with $`a_0<b`$. Let $`b_0`$ be the right endpoint of the failure component containing $`a_0`$. For every $`\gamma>0`$, arbitrarily close to $`b_0`$ on its left there is an **open interval** on which $`S`$ is real analytic,
```math
 -a S'(a)>\gamma S(a)>0,
```
and all contacts move on real analytic curves with constant respective finite even multiplicities $`m`$. At each such contact define
```math
 \mathcal R_m=\partial_a\partial_y^{m-2}L
             -\tfrac12 V'(a)\partial_y^m L .
```
Here and below the partial derivatives are evaluated at $`(a,S(a),y)`$ with the other arguments held fixed. Then
```math
 \boxed{\quad
 \mathcal R_m=
 -\tfrac12 (S'(a)+V'(a))\partial_y^m L
 < -\tfrac12\left(|V'(a)|+\gamma S(a)/a\right)|\partial_y^m L| <0 .
 \quad} \tag{5}
```
In particular at every one of these contacts the residual opposes the variance term and is strictly larger in magnitude. If instead $`S(a_*)>0`$, continuity gives an interval of positive last variances through $`a_*`$, with all contacts outside the Gaussian window on the side below $`a_*`$. Thus the endpoint alternative would itself require a persistent family of contacts away from the known one.

**Proof.** On every compact interval inside a component of $`\{S>0\}`$, $`S`$ and all contact locations are piecewise real analytic with finitely many pieces. To verify this, first use the transform of the original $`X_a`$ in the [complex parameter estimate](parameter-count.md#a-shrinking-complex-neighborhood-with-fourier-decay). For $`s>0`$ multiply the transform by
```math
 \frac{1}{c\mu_a}
 \exp\left(-\frac{s t^2}{2(c\mu_a)^2}-\frac{ity}{c\mu_a}\right)
```
and integrate in $`t`$ with factor $`1/(2\pi)`$. This gives $`h_{a,s}(y)`$ by rescaling. For complex arguments close to any real triple with $`a,s>0`$ the Gaussian decay absorbs the transform growth $`\exp(O(|t|\log(e+|t|)))`$. Hence $`h`$ and locally $`L`$ are real analytic in all three real variables.

Use a compact box with variance bounded away from zero and containing all the last contacts for the chosen parameter interval. This is possible by continuity, positivity of $`S`$ there and the uniform localization in the Gaussian criterion. Within this box the maximum variance with a zero of $`L`$ gives $`S`$. The graph of this maximum and the ordered contact locations are definable in the [o-minimal structure used for the parameter count](parameter-count.md#quasianalyticity-and-the-number-of-transitions), since it contains restricted analytic functions. Each fiber has finitely many contacts by spatial analyticity. Spatial multiplicity is uniformly bounded on this compact contact set, since at every point some finite spatial derivative is nonzero and remains so in a neighborhood. Cell decomposition thus gives a finite partition into points and intervals with continuous ordered contacts and fixed multiplicities.

At an order-$`m`$ contact, $`L,\ldots,\partial_y^{m-1}L`$ vanish and $`\partial_y^m L<0`$. The two equations $`\partial_y^{m-2}L=\partial_y^{m-1}L=0`$ have invertible Jacobian in $`(s,y)`$. In fact the first row is $`(\partial_y^m L/2,0)`$ by the heat equation, and the bottom right entry is $`\partial_y^m L`$. The analytic implicit function theorem gives real analyticity on the open pieces. Differentiating the first equation along a piece proves the equality in (5).

Finally $`a^\gamma S(a)>0`$ inside the component and tends to zero at $`b_0`$. In any sufficiently small left neighborhood choose two interior points with a strict decrease between them. Apply the finite partition on the closed interval between these points. Continuity forces a decrease on some analytic piece, hence a strictly negative derivative on an open subinterval. This gives the strict inequalities in (5). Nothing here requires a continuation of analytic branches through zero smoothing.

For (5) the generation series (3) applies with $`(-it-r)^m`$ replacing $`(-it-r)^2`$ in $`\Pi`$. Indeed the first variation is the $`m`$th derivative of the ratio of the density variation to $`h`$. The derivatives through order $`m`$ of $`1/h`$ at the contact agree with those of its tangent exponential since the log density derivatives of orders 2 through $`m`$ vanish. The error bound (4) then uses $`\int_0^\infty t^3(t^2+r^2)^{m/2}e^{-st^2/2}\,dt`$ in place of the displayed parenthesis, finite and explicit by the binomial theorem.

## Which subtree masses can supply a reversal?

The [mass response limit](mass-response.md#the-response-per-unit-of-logarithmic-mass) applies also on the analytic intervals of (5). Fix a contact there of order $`m`$ at a positive smoothing variance. Change the split parameter at logarithmic mass $`z=-\log p`$ while keeping the external Gaussian variance fixed. Denote the response density per unit of $`z`$ of $`\partial_y^{m-2}L`$ by $`K_m(z)`$. Then
```math
 e^z K_m(z)\longrightarrow
 \frac{1-q_2}{2\mu_a}V'(a)\partial_y^m L>0 .
```
Indeed rescale the density limit in that note, convolve with the fixed Gaussian, and apply the variation formula for the $`m`$th derivative of the log density. The resulting heat term is $`\partial_y^m L`$ since all spatial derivatives of $`L`$ through order $`m-1`$ vanish. At the same time the full response at fixed smoothing variance is $`-S'(a)\partial_y^m L/2<0`$ by (5). A return to log-concavity would therefore require a negative sum from the root and a bounded range of logarithmic masses, even at a higher-order contact.

There is an additional order of decay after subtracting the variance term. In the [path formula](mass-response.md#the-response-per-unit-of-logarithmic-mass) replace the root transform $`B`$ by $`R`$. The factor $`e^z R(te^{-z})`$ has modulus at most $`C_3|t|^3 e^{-2z}`$. The renewal density is bounded for $`z\ge2`$, and the Gaussian makes the projection integrable with every fixed polynomial weight. Thus the contribution to the residual per unit of $`z`$ is $`O(e^{-2z})`$. The replacement does give (3) with the order-$`m`$ projection, since summing over the path lengths gives the same linearized split iterates. Interchanging the sum and integral is justified by the nonnegative renewal density majorant, locally integrable down to zero. This isolates the unresolved sign in the finite masses, with an exponentially decreasing bound in the remaining logarithmic distance.

## What the split terms do at the known contact

Use $`c=48`$, $`a=a_*`$, $`s=0`$ and $`y=x_*`$. Here all terms refer to the same spatial point. No global shape assumption is used. The [interval verifier](../scripts/check_root_response.py) gives the following [enclosures](../results/root-response.txt).

| Contribution to the curvature derivative | Strict bounds |
|---|---|
| Variance term $`V'L_{yy}/2`$ | $`(0.000883,0.000885)`$ |
| Residual at the root $`\Pi R`$ | $`(-0.002196,-0.002194)`$ |
| Sum of residuals below the root | $`(0.002109,0.002111)`$ |
| Entire residual $`\mathcal R`$ | $`(-0.000087,-0.000085)`$ |

Thus the descendants cancel between 96% and 96.3% of the root residual. The variance term dominates what remains at this contact. Equation (2) would require at least full cancellation of the variance term at a different contact. The local calculation gives no global bound on that cancellation.

**Verification.** From the [local calculation](transition-singularities.md#a-singularity-that-other-spatial-regions-cannot-cancel) the diagonal derivative is $`d\in(0.0007979,0.0007981)`$ and $`-2d/L_{yy}\in(0.5303,0.5305)`$. The [variance formula](mass-response.md#the-variance-is-strictly-completely-monotone) uses $`g(t)=(1+t)\zeta(2,1+t)`$ where $`\zeta`$ here is the Hurwitz zeta function. The script uses $`g'(t)=\zeta(2,1+t)-2(1+t)\zeta(3,1+t)`$ by termwise differentiation. These inputs bound the variance term and the entire residual.

To separate the root, let $`g_u`$ be the conditional density of $`D`$ given $`U=u`$. Put
```math
 J=\frac1{f_a(y)}\mathbb E\left[UW(\partial_y-r)^2 g_U''(y)\right].
```
Then $`\Pi R=\Pi B-V'J`$ by Fourier inversion, with $`\Pi B`$ the [original root response](root-response.md). The descendant sum is obtained by subtracting $`\Pi R`$ from the entire residual. In the [root integral](root-response.md#integral-for-the-root-response) for $`J`$ replace $`\log(4uv)`$ by $`u/v`$ and replace the three functions evaluated at $`T`$ by $`f'', f^{(3)}, f^{(4)}`$, respectively. Indeed the two extra spatial derivatives give $`v^{-2}`$ and the weight is $`uv`$.

Here are the additional error bounds for that quadrature. Use the same rectangle, cells, analytic discs and notation as in the [root enclosure](root-response.md#enclosure). The [window polynomial error formula](beta-window.md) extends through order four by the same Taylor remainder with $`j=3,4`$. The real Fourier tail error for each derivative through order four is below $`10^{-15}`$ by the recorded tail integrals divided by $`\pi`$. The bound $`240 j!/(\pi(2.04-|\Im z|)^{j+1})`$ for the truncated derivatives gives a common bound of 60 on the real line and 1600 for $`|\Im z|\le1`$. The real bound 60 includes the tails. Since $`u/v\le1`$, the discarded real integrals cost at most
```math
 4\cdot10^7\cdot1080\int_0^{0.01}u^{11}\,du
   +1080\cdot8\cdot10^{-14}.
```
Replacing the density factors on the retained rectangle by their truncated versions costs at most $`48\cdot 2\cdot 9\cdot 120\cdot10^{-15}`$. On the same complex discs use $`|u/v|<1.02`$, $`|1/v|\le1/0.497`$, $`|uv|<0.26`$ and the strip bounds. The modulus of the integrand is below $`10^{10}`$. Hence the product quadrature error is at most $`4\cdot48\cdot0.5\cdot10^{10}4^{-40}/(1-1/4)`$. The added radius $`10^{-9}`$ covers the sum of all these errors before division by $`f_a(y)`$.

## What remains after the two tail cutoffs

At the known contact the bounds above imply
```math
 0.096<\frac{-\mathcal R}{V'L_{yy}/2}<0.099 .
```
In particular the opposing residual is less than one tenth of the variance term throughout a neighborhood on the contact set, by continuity. There is a unique nearby contact curve for $`a>a_*`$ sufficiently close. Its variance has right derivative in $`(0.5303,0.5305)`$ at $`a_*`$, in the scale $`c=48`$. Indeed $`L_s=L_{yy}/2<0`$ and the Jacobian of $`(L,L_y)`$ in $`(s,y)`$ is invertible at the contact. The ordinary implicit function argument is valid up to $`s=0`$ by extending $`L`$ to negative $`s`$ by its first Taylor polynomial in $`s`$ at zero. The extension is continuously differentiable by the uniform spatial and parameter derivative bounds. The [global uniqueness of the critical contact](critical-saddle.md) and compactness of last-contact positions identify this curve with the [least global smoothing variance](gaussian-criterion.md#what-the-gaussian-test-detects-at-the-local-threshold) in a right neighborhood.

The [global inversion at the critical parameter](critical-saddle.md) proves $`S(a_*)=0`$. Thus global log-concavity on $`(0,a_*]`$ is now equivalent to the following single condition. There is no open subinterval of $`(0,a_*)`$ with $`S>0`$ on which **every** last contact has
```math
 \frac{-\mathcal R_m}{V'(a)\partial_y^m L/2}>1 .
```
Here $`m`$ is the spatial order at the particular contact. The ratio is invariant under a constant change of scale.

Indeed global log-concavity gives $`S=0`$ throughout. Conversely, any earlier failing parameter lies in a failure component with a log-concave right endpoint $`b\le a_*`$. The [return asymptotic](return-pointwise.md) gives the prohibited strict inequality throughout a left neighborhood of $`b`$, with the excess asymptotic to a positive constant times $`(b-a)^{2\beta-1}`$. The exponent $`\beta`$ describes the width of the widest interval of positive curvature. This also deals with nontransverse and multiple contacts.

The [large-parameter example](large-residual.md) shows why a restriction on the contacts matters. At genuine local quadratic contacts of the same split equation the ratio can be arbitrarily large. The example is above $`a_*`$ and does not establish that these contacts are globally last. Excluding this behavior at globally last contacts below $`a_*`$ remains open.

The [derivative on a common split tree](return-transport.md) gives a real-space formula after standardizing the variance. An earlier return also forces a [strict crossing](return-chords.md) at three spatial positions and a positive smoothing variance, or at two consecutive equal scores of the original density.
