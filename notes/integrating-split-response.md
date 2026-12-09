# Integrating the response of successive split generations

Let $`f_a`$ be the density of the centered entropy variable for a symmetric beta split. Write $`r_a=(\log f_a)'`$, $`L_a=r_a'`$, and $`D(a)=\max_{l\le h}(r_a(h)-r_a(l))`$. We estimate the split response on approach to a possible return from a failing interval to a globally log-concave parameter $`b>0`$. The [exact derivative identity](return-chords.md#the-largest-increase-of-the-unsmoothed-score) and [score-gap expansion](score-gap-residues.md) identify a single possible nonintegrable term for the full response. Here we isolate the terms from individual generations and prove absolute integrability of their remainders, including the sum over the infinite tree. At a quadratic contact, sufficiently small subtrees also have a one-sided sign before any subtraction.

## The series and its parameter derivatives

Use the Fourier convention $`\phi_a(t)=\mathbb E e^{itY_a}`$. The [linearized split equation](split-response.md#an-expansion-over-every-generation) gives
```math
 g_{n,a}=\mathcal F^{-1}(\mathcal T_a^n R_a),\qquad
 \sum_{n\ge0}g_{n,a}=\partial_a f_a-\tfrac12 V'(a) f_a'',\qquad
 e_{n,a}=\partial_x(g_{n,a}/f_a).
```
Here $`V(a)=\mathrm{Var}(Y_a)`$, $`\mathcal T_a`$ differentiates either child, and $`R_a`$ is the root source with its variance contribution removed. In particular $`R_a(t)=O(|t|^3)`$ at zero for all positive parameters. On a compact interval $`I\subset(0,\infty)`$ put
```math
 Q=\max_{a\in I}\mathbb E_a[U^3+(1-U)^3]
   =\max_{a\in I}\frac{a+2}{2(2a+1)} < 1 .
```
For each pair of nonnegative integers $`j,k`$ there are constants $`C,d`$, independent of $`n`$, such that
```math
 \sup_{a\in I,\,x\in\mathbb R}
  |\partial_a^k\partial_x^j g_{n,a}(x)|
 \le C(1+n)^d Q^n .                                                  \tag{1}
```
On any compact spatial interval the same bound holds for $`e_{n,a}`$, since $`f_a`$ has a positive minimum there and all fixed derivatives are bounded.

For the proof, write $`P_i=B_1\cdots B_i`$ for the marked path masses, $`P_0=1`$, and $`W_i=P_{i-1}(1-B_i)`$ for its sibling masses. Symmetry gives the path integral for $`\mathcal T_a^n R_a(t)`$ with product measure $`\prod_{i=1}^n 2B_i^3\,d\mathrm{Beta}(a,a)(B_i)`$, of total mass $`q_3(a)^n`$. Its integrand is
```math
 P_n^{-3}R_a(tP_n)
 \exp\!\left(it\sum_{i=1}^n P_{i-1}(\mu_a-H(B_i))\right)
 \prod_{i=1}^n\phi_a(tW_i).
```
Differentiate this unnormalized integral at fixed edge proportions. Any fixed parameter derivative of $`R_a\!\left(z\right)`$ is bounded on the real line by $`C_k|z|^3e^{-c_k|z|}`$. At the origin this follows by differentiating its identically vanishing first three coefficients using the [joint small-frequency estimates](mass-response.md#a-mass-biased-path). At large frequencies differentiate the explicit root source under the beta integral. The two child frequencies have absolute values summing to $`|z|`$, and each differentiated transform has exponential decay. Polynomial factors in $`|z|`$ can be absorbed by reducing the rate.

Here are details of the decay in entropy units for all fixed parameter orders. For the path-length law $`X_a`$, the [shrinking complex parameter disk](parameter-count.md#a-shrinking-complex-neighborhood-with-fourier-decay) and Cauchy's estimate give exponential Fourier decay for every fixed parameter derivative, locally uniformly in positive real parameters. Thus the functions $`H_k=\partial_a^k f_{X_a}`$ are uniformly bounded and holomorphic on a common spatial strip for each finite list of orders. On the real line, $`H_0`$ decays faster than every fixed exponential, uniformly on a slightly larger compact parameter interval, by the [tilted density bounds](beta-left-curvature.md#1-real-estimates-and-uniformity). The same holds for $`H_k`$. Indeed polynomial interpolation at $`k+1`$ parameter nodes of spacing $`v`$ and Taylor's theorem bound $`H_k(x)`$ by $`C(v^{-k}e^{-R|x|}+v)`$ using the uniform bound on $`H_{k+1}`$. Choose $`v=e^{-d|x|}`$ and then $`R`$ large, treating bounded $`x`$ separately. To extend this decay to a smaller spatial strip, apply the three-lines theorem on each half strip to $`H_k(z)e^{-(z-x)^2}`$, centered at real $`x`$. The real boundary has exponentially small supremum in $`|x|`$ and the outer boundary has bounded supremum. Cauchy's estimate on a still smaller strip gives the same decay for any fixed number of spatial derivatives. Differentiate $`f_a(x)=f_{X_a}(x/\mu_a)/\mu_a`$. The resulting terms contain only these derivatives, bounded parameter-dependent coefficients and fixed powers of $`x`$. They decay exponentially on a common smaller spatial strip in entropy units. Shifting the Fourier integral to a line in that strip proves the asserted decay of $`\partial_a^k\phi_a`$.

Differentiating the beta weights up to order $`k`$ costs products and sums of $`\log(B_i(1-B_i))`$ and bounded derivatives of the beta normalizer. Under the normalized marked law these costs have second moments bounded by a polynomial in $`1+n`$, uniformly on $`I`$. Differentiating the phase or placing derivatives on sibling transforms also costs at most a polynomial in $`1+n,1+|t|`$, since only a fixed number of factors are differentiated and undifferentiated characteristic functions have modulus at most one. Retain exponential decay on the largest mass $`M_n=\max(P_n,W_1,\ldots,W_n)`$, whether its factor is differentiated or not. For all fixed $`s>0`$, $`\mathbb E_* M_n^{-s}`$ is bounded uniformly in $`n,a`$ under the normalized marked law. Indeed for $`M_n<\epsilon<1/(2m+2)`$ the first $`m`$ edges must all exceed $`1-2\epsilon`$. Their independence bounds this probability by $`C_m\epsilon^{m\min I}`$, and $`m`$ can be taken arbitrarily large. With $`n=0`$ put $`M_0=1`$. Fourier inversion with any fixed power of frequency, followed by Cauchy–Schwarz for the logarithmic weights times an inverse power of $`M_n`$, proves (1).

## Which terms have finite integrals?

Choose any maximizing pair on one of the [eventual root branches](score-gap-residues.md). Write $`a=b-t^q`$ and, on this branch, $`D=t^j G(t)`$ and $`h-l=t^p W(t)`$, where $`p,j,q`$ are positive integers and $`G(0),W(0)>0`$. The endpoints converge to the same point because the limiting analytic log-concave density has a strictly decreasing score between distinct positions. For $`t>0`$ put
```math
 C_n(t)=-\frac{W(t)}{G(t)}\int_0^1
   \partial_x e_{n,a}\big(l+u(h-l)\big)\,du .
```
The normalized contribution of generation $`n`$ is exactly $`t^{p-j} C_n(t)`$. By (1) and smoothness of the branches, the derivatives through any fixed order of $`C_n`$ are bounded by $`C(1+n)^d Q^n`$ uniformly down to $`t=0`$. Let $`J=j-p-q`$ and let $`P_n`$ be the Taylor polynomial of $`C_n`$ at zero through order $`J`$, taking zero when $`J<0`$. Then
```math
 \sum_{n\ge0}\int_0^{t_0}
   \big|t^{p-j}\big(C_n(t)-P_n(t)\big)\big|\,q t^{q-1}\,dt < \infty . \tag{2}
```
Indeed if $`J\ge0`$ Taylor's bound gives a power at least zero in the integrand after including the Jacobian. If $`J<0`$ the original power is already at least zero. The sum over $`n\ge N`$ is bounded by $`C'(1+N)^d Q^N`$. The heat term $`-A/D`$ has the same finite-polynomial reduction, since its numerator is a difference of the smooth function $`V' r_a''/2`$ evaluated at the left endpoint minus its value at the right endpoint. After summing, terms more singular than $`t^{-q}`$ cancel by the [exact identity for the full excess](score-gap-residues.md#a-return-forces-a-pole-with-residue-greater-than-one). The surviving coefficient of $`t^{-q}=1/(b-a)`$ would be $`j/q>1`$ at a return. Formula (2) proves integrability of the remainder even before the generations are summed. It leaves this one coefficient unresolved for the proposed subcritical exclusion.

For a transverse quadratic contact one can strengthen (2) to a uniformly bounded remainder. Let $`x_0`$ be the contact position and $`d=|\partial_a L_b(x_0)|>0`$. Take $`\delta=|a-b|`$ on the failing side, with $`l,h`$ the two roots bounding the positive interval. Here $`D`$ denotes the score increase for this interval, which is the global gap if this pair maximizes it. Put $`m=(l+h)/2`$ and $`\rho=(h-l)/2`$. The [quadratic factorization](transition-branches.md#quasianalytic-root-branches) gives
```math
 L_a(x)=H(a,x)(\rho^2-(x-m)^2),\qquad
 m=x_0+O(\delta),\qquad \rho^2=O(\delta).
```
Indeed $`m,\rho^2`$ are smooth functions of the two polynomial coefficients, and $`H`$ is smooth in the parameter by Cauchy's formula on the fixed circle. At the midpoint, $`H(a,m)\rho^2=L_a(m)=d\delta+O(\delta^2)`$, since $`L_b'(x_0)=0`$. Taylor expansion of $`H`$ around $`m`$ and integration from $`m-\rho`$ to $`m+\rho`$ cancel the odd term and give $`D/(h-l)=(2/3)d\delta+O(\delta^2)`$. Applying the same symmetric averaging to $`\partial_x e_{n,a}`$ gives
```math
 \frac{e_{n,a}(l)-e_{n,a}(h)}{D}
 =-\frac{3\,\partial_x e_{n,b}(x_0)}{2d\delta}+O(B_n),\qquad
 \sum_{n\ge0}B_n<\infty .
```
By (1) one may take $`B_n=C(1+n)^{d_0} Q^n`$ with a fixed polynomial exponent. Thus after the explicit poles are removed, even the sum of the absolute remainders stays bounded at a transverse quadratic contact on either side.

There is also a truncation that gives an integrable error without any subtraction. Put $`w=h-l`$. Once $`D>0`$, retain the generations with $`0\le n<N`$, where
```math
 N=\max\!\left(0,\left\lceil\frac{\log(w/D)}{-\log Q}\right\rceil\right).
```
The case $`k=0`$ in the proof of (1) has no polynomial loss in $`n`$. Thus the omitted sum in the normalized response has magnitude at most $`C Q^N w/D\le C`$ on the compact contact neighborhood, uniformly as the gap collapses. This isolates all possible divergence in an explicitly increasing number of generations. It is not legitimate to hold $`N`$ fixed in this estimate and let $`D\to0`$.

## The sign of the contribution from small subtrees

There is a stronger conclusion about *all* descendants beyond a fixed mass cutoff when the limiting contact is spatially quadratic. At masses first reaching $`p\le\epsilon`$ attach independent entropy limits of parameter $`\beta`$, leaving ancestors at parameter $`a`$. Let $`K_\epsilon(a,x)`$ be the resulting density derivative in $`\beta`$ at $`\beta=a`$. The [small-subtree response theorem](mass-response.md) gives, uniformly in space with each fixed spatial derivative at the fixed parameter $`b`$,
```math
 \epsilon^{-1}K_\epsilon(b,\cdot)
 \longrightarrow c_b f_b'',\qquad
 c_b=\frac{(1-q_2(b))V'(b)}{2\mu_b}<0 .
```
At a quadratic contact $`x_0`$ both $`L_b,L_b'`$ vanish and $`L_b''(x_0)<0`$. Hence $`\epsilon^{-1}\partial_x^2(K_\epsilon/f_b)(b,x_0)\to c_b L_b''(x_0)>0`$. Choose one sufficiently small **fixed** cutoff. This strict sign persists on a parameter-position neighborhood of the contact. For fixed cutoff, truncate the stopped-tree expectation at finite depth. The split densities are continuous in the parameter, and any given split mass equals the cutoff with probability zero. The locally uniform geometric bound for reaching the truncation depth and the uniform moment and Fourier bounds in the small-subtree theorem allow passage to the limit. For a maximizing pair collapsing to $`x_0`$, the contribution to $`D'`$ is
```math
 \partial_x(K_\epsilon/f_a)(a,h)-\partial_x(K_\epsilon/f_a)(a,l)
 =\int_l^h\partial_x^2(K_\epsilon/f_a)(a,x)\,dx>0 .
```
The adverse part of this contribution to $`-D'/D`$ is identically zero near the contact. This uses the raw small-subtree response including its own variance change. Generations and mass cutoffs partition the tree differently.

At a contact of even spatial order $`m>2`$, the same argument gives a positive $`(m-2)`$nd spatial derivative of $`H_\epsilon=\partial_x^2(K_\epsilon/f_a)`$ near $`(b,x_0)`$ for a sufficiently small fixed cutoff. In fact at the limiting point $`\partial_x^m(f_b''/f_b)=L_b^{(m)}<0`$ since $`f_b''/f_b=L_b+r_b^2`$ and the required lower derivatives of $`L_b`$ vanish. The Taylor remainder of $`H_\epsilon(a,x)`$ about fixed $`x_0`$ after degree $`m-3`$ is therefore nonnegative on both sides, because $`m-2`$ is even. Only the lower Taylor coefficients of this part of the tree can contribute adversely.

The full sign required below $`a_*`$ includes the ancestors. At the [known opening](score-gap-residues.md#the-known-opening-in-the-symmetric-family), even the root alone has a positive pole coefficient exceeding the favorable variance coefficient. The conclusions above control the integrable errors and locate the remaining signed contribution. Bounding that coefficient below the threshold remains open. A [two-parameter split path](subcritical-two-level.md) exhibits repeated positive poles at local returns when the root and descendants vary separately.
