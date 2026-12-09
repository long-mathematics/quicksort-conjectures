# A Gaussian test for log-concavity with two scalar unknowns

**Research note · 8 December 2026.** This is an alternative to the [polynomial characterization](beta-matrix.md#a-one-variable-criterion). It applies in particular to every symmetric beta split. The equations below involve expectations of bounded functions of the limit variable. They require no choice of polynomial degree and no differentiation of its density.

Subsequent results give a [centered test with variance below one](gaussian-tilts.md), [uniform exclusion on a spatial interval near the transition](gaussian-window.md), and [score restrictions near parameter zero](gaussian-endpoint.md). A [counterexample for the split operator](gaussian-split-obstruction.md) explains why conditional log-concavity alone leaves a gap.

## The test

Let $`X`$ have a positive smooth density $`f`$ with $`f,f',f''`$ bounded and exponentially decreasing at both ends. For $`s>0`$ and $`y\in\mathbb R`$ put
```math
 B_j(s,y)=\mathbb E\left[X^j e^{-(X-y)^2/(2s)}\right].
```
Let $`Q_{s,y}`$ be the probability law obtained by applying this Gaussian weight and normalizing. Write $`m,V,C_3,C_4`$ for its mean, variance, third and fourth **central moments**. In particular $`m=B_1/B_0`$.

**Theorem 1.** The following statements are equivalent.

1. $`f`$ is log-concave.
2. $`V(s,y)<s`$ for every $`s>0`$ and every $`y`$.
3. The single equation $`V(s,y)=s`$ has no solution with $`s>0`$.

**Theorem 2.** Suppose also that $`X`$ has all real exponential moments and $`(\log f)''<0`$ outside a compact interval. Then log-concavity is equivalent to the **absence of a simultaneous solution**
```math
 \boxed{\quad V(s,y)=s,\qquad C_3(s,y)=0,\qquad s>0 .\quad}
```
One may further require $`C_4(s,y)\le3s^2`$ without changing the equivalence. If log-concavity fails, a solution exists at the largest Gaussian variance at which the smoothed log density has any zero curvature. This variance is positive and finite. All solutions lie in a bounded region in $`(s,y)`$, possibly approaching $`s=0`$.

In raw expectations the simultaneous equations are simply
```math
 \begin{aligned}
 B_0 B_2-B_1^2-s B_0^2&=0,\\
 B_0^2 B_3-3B_0B_1B_2+2B_1^3&=0.
 \end{aligned}
```
The [left](beta-left-curvature.md) and [right](beta-right-curvature.md) tail results supply the extra curvature hypothesis for every $`a>0`$ in the symmetric beta family. The bounded search region can be chosen uniformly on any compact interval of positive parameters. For the entropy scaling $`Y_a`$, the [left-tail argument at zero](beta-left-zero.md) allows the interval to include zero too. Neither theorem asserts that testing finitely many points in that region suffices.

## Proof of Theorem 1

Let $`h_s=f*\varphi_s`$, where $`\varphi_s`$ is the centered normal density of **variance** $`s`$, and write $`L_s=\log h_s`$. Differentiation of the integral gives the Gaussian conditional-variance identity, as in [Brigati and Pedrotti, equation (2.2)](https://research-explorer.ista.ac.at/download/20591/20596/2025_ElectronJourProbab_Brigati.pdf#page=5), and its next two derivatives
```math
 L_s'=\frac{m-y}{s},\quad
 L_s''=\frac{V-s}{s^2},\quad
 L_s'''=\frac{C_3}{s^3},\quad
 L_s^{(4)}=\frac{C_4-3V^2}{s^4}.
```
Indeed differentiation of an expectation under $`Q_{s,y}`$ with respect to $`y`$ adds covariance with $`X/s`$ besides any explicit derivative. All Gaussian-weighted moments are finite.

There is also a direct link to the polynomial criterion. Write $`r=f'/f`$. Integrating the derivative of $`(x-m)e^{-(x-y)^2/(2s)} f(x)`$ over the line gives
```math
 \frac{V}{s}-1=\operatorname{Cov}_{Q_{s,y}}(X,r(X)).
 \tag{1}
```
For a log-concave density $`r`$ is nonincreasing and cannot be constant on the entire line. The independent-copy covariance formula and positivity of the weighted density make (1) strictly negative, including when the original curvature has isolated zeros. This proves 1 implies 2, and 2 implies 3 immediately.

Conversely, if log-concavity fails then $`(\log f)''(y)>0`$ somewhere. At this same fixed $`y`$, Gaussian approximation gives $`L_s''(y)>0`$ for small positive $`s`$, so $`V>s`$. As $`s\to\infty`$ the weights converge boundedly to 1 and $`V\to\operatorname{Var}X`$. Continuity gives a solution of $`V=s`$ in between, proving Theorem 1. In particular the Gaussian family detects every violation found by an arbitrary polynomial square.

## Why a zero third moment can be required

First we confine the mean of every possible obstruction. In the tails the score $`r`$ decreases to $`-\infty`$ on the right and increases without bound towards the left. Any finite limiting slope would contradict the exponential moment hypothesis by integrating the slope bound. Choose $`R`$ such that for $`|m|\ge R`$,
```math
 (x-m)(r(x)-r(m))\le0\qquad\text{for every real }x ,
```
with strict inequality near $`m`$ for $`x\ne m`$. This follows from strict decrease in both tails and boundedness of the score on the intervening compact interval. Taking expectations in (1) shows $`V<s`$ for these means.

Next write the weight up to a constant as $`\exp(\theta X-pX^2/2)`$, $`\theta=y/s`$, $`p=1/s`$. For $`0\le p\le1`$ the mean increases strictly in $`\theta`$ because its derivative is the variance. For each $`p`$ it ranges over the entire line, by positive mass on every interval and comparison of exponential weights, or by convexity of the log normalizer and its growth faster than any affine function at either end. By continuity and compactness, $`|m|\le R`$ thus forces $`|\theta|\le B`$ uniformly over $`0\le p\le1`$. The variances on this compact rectangle are bounded. Hence $`V<s`$ for all sufficiently large $`s`$, uniformly in $`y`$.

Finally for every fixed $`S`$, as $`s\downarrow0`$ we have $`m(s,y)\to y`$ at every fixed $`y`$ by Gaussian approximation. For each $`s>0`$ the mean is strictly increasing and onto as a function of $`y`$. Including the continuous values at $`s=0`$ and using compactness of $`[0,S]`$, choose two fixed positions whose means bracket $`[-R,R]`$ strictly for all those variances. Thus all points with $`V\ge s`$ lie in a bounded region.

If $`f`$ is not log-concave, take the supremum of the positive variances at which $`V\ge s`$ somewhere. By Theorem 1 and the argument above it is strictly positive, finite and attained. At this last variance $`s_*`$ we must have $`V\le s_*`$ everywhere by continuity, with equality at some $`y_*`$. Consequently $`L_{s_*}''`$ has a maximum of zero there. The displayed derivative identities give exactly the claimed equations and fourth-moment inequality. Conversely any such solution contradicts Theorem 1.

The smoothed densities are log-concave exactly from $`s_*`$ onwards. Indeed log-concavity at an earlier variance would give strict negative curvature at every larger variance by Theorem 1 and the Gaussian semigroup identity. If the original density is log-concave take $`s_*=0`$.

For a compact positive beta parameter interval all steps can be made uniform. The tail theorems give common cutoffs, and continuous dependence gives bounded scores on compact rectangles. Monotonicity on the tails and a finite cover give uniform divergence of the scores. The remaining finite covers and moment bounds work with the parameter included. Uniformity at $`s=0`$ for the means at fixed positions follows from joint continuity of the densities, a uniform bound for their derivatives, and positive minima on compact rectangles.

## Evaluation from the split law

For example, compute the four quantities $`B_0,\ldots,B_3`$ from the characteristic function $`\phi(t)=\mathbb E e^{itX}`$. With $`W_j(t)=i^{-j}\phi^{(j)}(t)`$,
```math
 B_j(s,y)=\sqrt{\frac{s}{2\pi}}\int_{\mathbb R}
 e^{-st^2/2-ity}W_j(t)\,dt.
```
Equivalently, integrate by parts $`j`$ times to differentiate the Gaussian kernel and use only $`\phi`$. The split equation for $`Y_a=\mu X_a`$ gives
```math
 \phi(t)=\mathbb E\!\left[e^{it(\mu-H)}
 \phi(tU)\phi(t(1-U))\right].
```
Finite-tree iteration from 1 converges by mean-square contraction. Each $`B_j`$ also follows by finite-tree expectation directly, since the integrand is bounded and continuous. This avoids a possibly divergent expansion of a Gaussian weight in raw moments.

At the candidate threshold the distinction between $`s=0`$ and $`s>0`$ matters. An isolated zero of the original log curvature is compatible with log-concavity. A zero after any strictly positive amount of Gaussian smoothing rules it out.

## Three equations for a whole parameter interval

Take $`X=Y_a=\mu_a X_a`$ and any $`b>0`$. This includes the choice $`b=a_*`$ from the [transition theorem](beta-transition.md). Write $`w(a)=a(b-a)`$. The following criterion does not require checking the endpoint laws separately or bounding a search region uniformly as $`a`$ decreases to zero.

**Theorem 3.** All the densities for $`0<a\le b`$ are log-concave **if and only if** the following three equations have no solution with $`0<a<b`$, $`s>0`$, $`y\in\mathbb R`$.
```math
 \boxed{\begin{aligned}
 V&=s,\\
 C_3&=0,\\
 2s w(a)\,\partial_a V&=(1+s)w'(a)(C_4-3s^2).
 \end{aligned}}
```
One can again require $`C_4\le3s^2`$. The parameter derivative is taken at fixed $`s,y`$. Any continuously differentiable weight positive in the interior and zero at both ends works.

**Proof.** Let $`S(a)`$ be the last variance from Theorem 2, with value zero in the log-concave case. It is continuous at every positive parameter. To see upper semicontinuity, use the uniform boundedness of the positions and variances on a compact positive parameter neighborhood. Any positive subsequential limit of last variances gives a zero of $`V-s`$ by continuity after taking a subsequence of the associated positions. For lower semicontinuity take $`0<s<S(a)`$. The density at variance $`s`$ is not log-concave, so $`V(s,y)>s`$ somewhere. This strict inequality persists nearby.

If any law in the specified range fails, an interior law fails by continuity, including in the case of a failure at $`b`$. The function
```math
 a\longmapsto w(a)\frac{S(a)}{1+S(a)}
```
extends continuously by zero to both endpoints since the fraction lies in $`[0,1]`$. It attains a positive maximum $`M`$ at an interior point $`a_0`$. Write $`s_0=S(a_0)`$ and choose a contact position $`y_0`$ at this variance. Near $`a_0`$,
```math
 s(a)=\frac{M}{w(a)-M}\ge S(a),\qquad
 s(a_0)=s_0,\qquad s'(a_0)=-s_0(1+s_0)\frac{w'(a_0)}{w(a_0)} .
```
Thus $`V(a,s(a),y_0)-s(a)`$ has a local maximum of zero at $`a_0`$. This argument needs no derivative of $`S`$ and no uniqueness of the contact. At fixed $`a,y`$,
```math
 \partial_s V=\frac{\operatorname{Cov}_{Q_{s,y}}((X-m)^2,(X-y)^2)}{2s^2}
 =\frac{C_4-V^2+2(m-y)C_3}{2s^2}.
```
At the contact $`V=s`$ and $`C_3=0`$. Differentiating at the maximum therefore gives the third equation. Conversely, the first equation alone at any positive variance witnesses failure by Theorem 1.

**Computing the derivative.** Here is a justification that uses only the split equation. On a compact positive parameter interval write $`\mathcal T_a`$ for the characteristic-function iteration above, $`\phi_a`$ for its fixed point and $`P_a`$ for the beta measure. The partial derivative at fixed input $`\phi`$ is
```math
 B_a[\phi](t)=\mathbb E_a\!\left[e^{it(\mu_a-H)}\phi(tU)\phi(tV)
 \left(it\mu_a'+\log(UV)-\mathbb E_a\log(UV)\right)\right],\quad V=1-U
```
where $`V`$ in this display denotes the second split proportion. For $`\phi=\phi_c`$ from the same interval this is $`O(t^2)`$ uniformly. At zero both the constant and linear coefficients vanish because every split toll has mean zero and the input is centered. Bounded second moments and uniform integrability of the log factor give a uniform quadratic remainder for $`|t|\le1`$, and for $`|t|>1`$ the bound follows directly.

For functions vanishing at zero use the norm $`\sup_{t\ne0}|h(t)|/t^2`$. Linearization in the input gives
```math
 (\mathcal L_a h)(t)=\mathbb E_a e^{it(\mu_a-H)}
 [h(tU)\phi_a(tV)+\phi_a(tU)h(tV)] .
```
On functions of finite norm the operator norm is bounded by $`q=\sup_a\mathbb E_a(U^2+V^2)<1`$. The same estimate for differences of characteristic functions shows that $`\phi_a`$ is Lipschitz in parameter in this difference norm. In fact
```math
 \partial_a\phi_a(t)=\sum_{n\ge0}\mathcal L_a^n B_a[\phi_a](t).
```
To verify pointwise differentiation, subtract the two fixed-point equations at $`a+h`$ and $`a`$. For the input difference expand the product using one factor at each parameter. The resulting linear operator still has norm at most $`q`$. The parameter source at fixed input is a difference quotient bounded uniformly by $`C t^2`$. Iterate the linear equation. Each fixed term converges by dominated convergence and the remaining tail after $`n`$ terms is bounded by $`Ct^2 q^n/(1-q)`$. This proves the formula and continuity by the same argument. In the Gaussian integral for the raw expectations, move the frequency derivatives onto the kernel before substituting this series. Gaussian decay justifies differentiation and termwise integration.

This reduction replaces arbitrarily high degree polynomial searches by a system involving the first four Gaussian-weighted moments and one parameter derivative. It does not establish absence of solutions at $`b=a_*`$.

## A two-variable test for the entire parameter range

There is a smaller system if one works on the Fourier side. Take $`X=Y_a`$ as above and define
```math
 I_j(a,x)=\frac1\pi\Re\int_0^\infty(-it)^j e^{-itx}\phi_a(t)\,dt,\qquad
 D=I_0 I_2-I_1^2 .
```
Thus $`I_j`$ is a spatial density derivative. Use the same weight $`w(a)=a(b-a)`$.

**Theorem 4.** Log-concavity on the entire range $`0<a\le b`$ is equivalent to absence of solutions in $`0<a<b`$, $`x\in\mathbb R`$ of
```math
 \boxed{\quad I_0 I_3=I_1 I_2,\qquad
 w\,\partial_a D+w'D=0,\qquad D>0.\quad}
```
One can restrict to points where the Hessian of $`wD`$ is negative semidefinite whenever it exists. This reduction requires neither asymptotic curvature estimate. It only needs uniform bounds and decay of the density and its first two derivatives through the zero-parameter limit.

Indeed $`wD`$ tends uniformly to zero as $`a`$ approaches either endpoint or $`|x|`$ tends to infinity by the [endpoint estimates](beta-zero.md) and the [compact positive parameter estimates](split-shape.md#analyticity-and-strict-positivity). A positive value even at $`a=b`$ for $`D`$ gives a positive interior value for $`wD`$ by continuity. Its positive maximum is therefore attained at an interior point. The two equations are the vanishing spatial and parameter derivatives there. The converse follows immediately from $`D>0`$.

For the parameter derivative under Fourier inversion, fix a compact positive parameter interval and write $`|\phi_a(t)|\le C e^{-c|t|}`$ uniformly. Let $`h_a=\partial_a\phi_a`$, given by the series above. The source $`B_a[\phi_a]`$ is $`O((1+|t|)e^{-c|t|})`$ since the two child frequencies sum to $`t`$ and the score has bounded first absolute moment. For $`0<d<c`$ the equation for $`h_a`$ gives
```math
 e^{d|t|}|h_a(t)|\le C_0+
 2 C\,\mathbb E_a\!\left[e^{-(c-d)|t|(1-U)}\right]
 \sup_{|r|\le|t|} e^{d|r|}|h_a(r)|.
```
The multiplier tends uniformly to zero by dominated convergence using an integrable beta envelope on the compact parameter interval. Above a common frequency threshold it is below $`1/2`$. Taking suprema first on finite frequency intervals and using $`h_a(t)=O(t^2)`$ on the initial interval gives $`|h_a(t)|\le C' e^{-d|t|}`$. Thus every $`I_j`$ is continuously differentiable in $`a`$, with the derivative obtained by replacing $`\phi_a`$ by $`h_a`$. The same proof applies after any fixed positive rescaling, for instance $`48Y_a`$.

For $`b=a_*`$, the [wide-window proof](beta-window.md) rules out the inequality $`D>0`$ on the whole region $`12\le a\le a_*`$, $`-5.75\le48x\le42`$. The [global stability argument](beta-right-curvature.md) rules it out for all $`x`$ in a parameter neighborhood of 1. What remains is to exclude positive stationary values elsewhere. By the [uniform left](beta-left-zero.md) and [uniform right](beta-right-curvature.md) tail results, the inequality $`D>0`$ confines this search to a bounded spatial interval, even as $`a`$ approaches zero. The two equations need not have only finitely many roots merely because there are two unknowns.

## What the Gaussian test detects at the local threshold

Use $`Z=48Y_a`$ and the [local contact](beta-transition.md) $`(a_*,x_*)`$. Write $`g_s`$ for $`\pi`$ times the density of $`Z`$ smoothed with Gaussian variance $`s`$, allowing $`s=0`$. Let $`D=g_s g_s''-(g_s')^2`$. For $`a>a_*`$ sufficiently close to the threshold, the Gaussian test has a solution near the contact. Its variance satisfies
```math
 s_{\rm loc}(a)=c(a-a_*)+o(a-a_*),\qquad
 0.5303<c<0.5305 .
```
This branch also gives the least variance $`S(a)`$ at which the entire density becomes log-concave, for $`a>a_*`$ sufficiently close. Indeed the [global theorem](critical-saddle.md) gives $`S(a_*)=0`$ and exactly one curvature zero there. The continuity of $`S`$ and the uniform compactness of last-contact positions, proved above, force any sequence of last contacts as $`a\downarrow a_*`$ to tend to $`(0,x_*)`$ in variance and position. Local uniqueness from the implicit function theorem below then gives $`S(a)=s_{\rm loc}(a)`$.

In fact $`D=D_x=0`$ at the original contact and $`D_{xx}<0`$. At that point the heat equation $`\partial_s g_s=g_s''/2`$ gives
```math
 D_s=\tfrac12 D_{xx}+(g_s'')^2-g_s'g_s'''=\tfrac12 D_{xx}.
```
The last cancellation uses $`g_s>0`$ and both contact equations. The Jacobian of $`(D,D_x)`$ with respect to $`(s,x)`$ is thus invertible. Differentiability up to $`s=0`$ follows from the exponential Fourier bounds just proved. For the implicit function theorem one may extend each function $`F`$ to negative $`s`$ by $`2F(0)-F(-s)`$ with the other variables fixed, a continuously differentiable extension. The resulting contact curve has
```math
 s_{\rm loc}'(a_*)=-2\,\partial_a D/D_{xx}.
```
The [verifier](../scripts/check_beta_transition.py) evaluates this ratio on the certified parameter and location intervals with $`s=0`$. The Lipschitz enclosures for the omitted Fourier tails apply to the continuous derivatives at the contact. See the [recorded result](../results/beta-transition.txt). The derivative is positive, so the actual branch has positive variance for $`a>a_*`$ nearby. The equations $`D=D_x=0`$ there are precisely $`V=s`$ and $`C_3=0`$ for $`Z`$.
