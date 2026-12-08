# The root split moves curvature in the opposite direction

**Research note · 8 December 2026.** Computer-assisted proof awaiting independent review. We use the [local beta transition](beta-transition.md) $`(a_*,x_*)`$ in the scale $`Z_a=48\mu_a X_a`$. Write $`H(u)=-u\log u-(1-u)\log(1-u)`$ and $`\mu_a=\mathbb E_a H(U)`$.

Allow the root parameter $`\alpha`$ and all descendant parameters $`\beta`$ to vary separately. Let $`L(\alpha,\beta,x)`$ be the second logarithmic derivative in $`x`$ of the density of
```math
 48(\mu_\alpha-H(U))+U Z_{\beta,1}+(1-U) Z_{\beta,2},
 \qquad U\sim\operatorname{Beta}(\alpha,\alpha)
```
with independent inputs. On the diagonal this is the original law by the split recursion.

**Theorem.** At $`(a_*,a_*,x_*)`$,
```math
 -0.001601<\partial_\alpha L<-0.001599,\qquad
 \partial_\beta L>-\partial_\alpha L>0 .
```
Thus the response of the descendants more than compensates for a negative response from the root. This rules out a proof that each generation contributes nonnegatively at the known contact. The signs require no assumption of global log-concavity at $`a_*`$.

In fact the local transition in this two-parameter model is a continuously differentiable curve $`\beta=b(\alpha)`$ with $`b(a_*)=a_*`$ and $`0.667<b'(a_*)<0.668`$. Locally, positive log curvature appears near $`x_*`$ for $`\beta>b(\alpha)`$. To see this, the [parameter regularity proof](parameter-count.md) gives smooth densities for the children. For the first parameter derivatives of the output and their spatial derivatives through order four, differentiating a child density under convolution costs at most a constant times $`u^{-5}`$ or $`(1-u)^{-5}`$ by scaling the differentiated factor and using the other as a probability measure. These are integrable for parameters near 12. The bound on the parameter derivative of the child density after rescaling follows from the uniform parameter bounds there and the [decay of spatial derivatives](split-shape.md#analyticity-and-strict-positivity). The same bounds ensure continuity by dominated convergence, with the other child represented by its probability law. The root parameter derivative only introduces a bounded translation derivative and integrable log factors. Thus the implicit function theorem first gives a local strict maximum in $`x`$ from $`L_x=0`$, $`L_{xx}<0`$, and then gives the transition curve from $`\partial_\beta L>0`$. Its slope is $`-\partial_\alpha L/\partial_\beta L`$. By the chain rule the diagonal derivative is $`d=\partial_\alpha L+\partial_\beta L`$. The [transition calculation](transition-singularities.md#a-singularity-that-other-spatial-regions-cannot-cancel) gives $`0.0007979<d<0.0007981`$. Thus $`\partial_\beta L=d-\partial_\alpha L>0`$, and the [interval calculation](../results/root-response.txt) bounds the slope by substituting these enclosures in $`1/(1+d/(-\partial_\alpha L))`$.

The [full split response](split-response.md#what-the-split-terms-do-at-the-known-contact) separates the change of variance from the other effects at the root and below it. The verifier now computes both decompositions.

## Integral for the root response

Write $`a=a_*`$, $`x=x_*`$, $`f=f_{Z_a}`$, $`r=f'(x)/f(x)`$ and $`v=1-u`$. For a first variation $`q`$ of the density at the contact the variation of $`L`$ is $`(q''-2r q'+r^2 q)/f`$ there, using $`L=0`$. The root translation derivative vanishes because $`L_x=0`$. Differentiating the beta weight contributes $`\log(uv)`$ minus its expectation, and any additive constant is immaterial since $`(\partial_x-r)^2 f(x)=0`$ with $`r`$ held fixed. By symmetry,
```math
 f(x)\partial_\alpha L
 =\int_0^{1/2}\!\int_{\mathbb R}
 \frac{2(uv)^{a-1}\log(4uv)}{\mathrm B(a,a)v}\, f(z)
 \left[\frac{f''(T)}{v^2}-\frac{2r f'(T)}v+r^2 f(T)\right]\,dz\,du,
 \qquad T=\frac{x-48\mu_a+48H(u)-uz}{v}.
```

## Enclosure

Use the [window calculation](beta-window.md) with centers extended to the integers from $`-33`$ to $`42`$. The same proof applies since the absolute values of the centers stay at most 42. The [verifier](../scripts/check_root_response.py) uses the [certified parameter and position brackets](beta-transition.md) and checks $`|r|<1`$, $`-27<x-48\mu_a<-26`$, $`1/\mathrm B(a,a)<2\cdot10^7`$.

For the estimates below, $`f_0`$ denotes Fourier inversion restricted to $`|t|\le29`$, extended to complex spatial arguments. By the [Fourier bounds](beta-transition.md#4-uniform-tail-and-parameter-differences), for $`0\le j\le2`$,
```math
 \|f^{(j)}-f_0^{(j)}\|_\infty<10^{-18},\qquad
 |f_0^{(j)}(z)|\le\frac{240 j!}{\pi(2.04-|\Im z|)^{j+1}}
 \quad(|\Im z|\le1).
```
The first bound is on the real line. Hence the derivatives through order two of both functions are bounded by 40 there, and those of $`f_0`$ are bounded by 160 on this strip.

* On $`0<u<0.01`$ use $`|\log(4uv)|\le-\log u`$. The omitted contribution is at most $`4\cdot10^7\cdot720\int_0^{0.01}u^{11}(-\log u)\,du<2\cdot10^{-14}`$.
* On $`0.01\le u\le1/2`$ use $`|\log(4uv)|<5`$. Restricting $`z`$ to $`[-5.75,42]`$ costs at most $`5\cdot720\cdot8\cdot10^{-14}`$ by the [window mass bound](beta-window.md). Replacing both density factors by their truncated versions inside the rectangle costs at most $`48\cdot5\cdot1440\cdot10^{-18}`$.
* Use 20-node Gauss–Legendre quadrature separately in each variable, on cells of length $`0.0014`$ for $`u`$ and at most $`0.5`$ for $`z`$. In each variable with the other real the truncated integrand is holomorphic and bounded by $`10^9`$ on the complex disc about each cell midpoint of radius $`0.003`$ for $`u`$ or 1 for $`z`$.

For the last assertion, a complex $`z`$ in its disc gives $`|\Im T|\le1`$. For complex $`w`$ within $`0.003`$ of the real $`u`$, continue the logarithms on the right half-plane and use
```math
 T'(w)=\frac{x-48\mu_a-z-48\log w}{(1-w)^2}.
```
Its modulus is below 300. Indeed $`|\arg w|<0.31`$, and splitting the real centers into $`[0.01,0.1]`$, $`[0.1,0.3]`$, $`[0.3,0.5]`$ bounds the absolute real part of the numerator by 220, 93 and 40 respectively, while $`|1-w|`$ is at least $`0.897`$, $`0.697`$ and $`0.497`$ respectively. Thus $`|\Im T|\le0.9`$. Also $`|w(1-w)|<0.26`$ and $`|\log(4w(1-w))|<6`$. Substitution of these bounds gives the stated modulus bound.

In both variables the ratio of the cell half-length to the disc radius is at most $`1/4`$. Taylor truncation through degree 39 and positivity of the quadrature weights therefore bound the total quadrature error by
```math
 4\cdot48\cdot0.5\cdot10^9\,4^{-40}/(1-1/4)<2\cdot10^{-13}.
```
The factor four accounts for integral and quadrature errors in each of two successive integrations. At the real nodes use the window polynomials with twice their error radii. This covers $`f_0`$ as well, since the proof of the error bounds first encloses the truncated derivatives before adding Fourier tails. The doubled radii also permit offsets $`0.5001`$ from a center because $`(0.5001/0.5)^{47}<2`$. The verifier checks every offset. Adding a total error radius $`10^{-9}`$ to the numerator covers all the discarded integrals and quadrature errors. Division by the positive density enclosure gives the result.
