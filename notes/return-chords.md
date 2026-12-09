# Score differences and returns to log-concavity

The [critical law](critical-saddle.md) is log-concave. If log-concavity fails at an earlier positive parameter, there must be a *strictly directed crossing* detectable from the split recursion. We give two versions. The first uses expectations of bounded Gaussian functions and the mean-square derivative on the split tree. The second uses two consecutive equal values of the score of the original density. The final section gives the sign of the variance contribution at the largest increase of the unsmoothed score.

## Three points at a fixed positive smoothing variance

Use the centered entropy variable $`Y_a`$, its variance $`V(a)`$, and the [differentiated split tree](return-transport.md). On the common split-quantile coupling put
```math
 Z=Y_a/\sqrt V,\qquad
 J=\partial_aY_a-\frac{V'}{2V}Y_a,\qquad
 \partial_a Z=J/\sqrt V .
```
Thus the split recursion determines the joint law of $`Y_a,J`$, with $`\mathbb E J=\mathbb E(Y_aJ)=0`$. For fixed $`s>0`$ define
```math
 K_x(z)=e^{-(x-z)^2/(2s)},\qquad
 g(a,x)=\log\mathbb E K_x(Z),\qquad
 B(a,x)=\frac{\mathbb E[(x-Z)K_x(Z)J]}{s\sqrt V\,\mathbb E K_x(Z)} .
```
Both Gaussian weights, $`K_x(Z)`$ and $`(x-Z)K_x(Z)`$, are bounded. The mean-square parameter derivative gives $`B=\partial_a g`$. Up to an additive constant $`g`$ is the log density of $`Z+N(0,s)`$ with independent Gaussian noise. For three positions $`l<m<r`$ write $`\theta=(r-m)/(r-l)`$.

**Theorem.** Every density for $`0<a\le a_*`$ is log-concave if and only if there is no $`0<a<a_*`$ and no choice of $`s,l,m,r`$ as above with
```math
 \begin{aligned}
 g(a,m)&=\theta g(a,l)+(1-\theta)g(a,r),\\  B(a,m)&>\theta B(a,l)+(1-\theta)B(a,r).
 \end{aligned}                                                     \tag{1}
```
One may prescribe $`s=1/n`$ for positive integers $`n`$ and restrict all three positions to rational numbers. In fact if a failing component ends at $`b\le a_*`$, every left neighborhood of $`b`$ contains crossings for every sufficiently large $`n`$. The parameter and the three positions may depend on $`n`$.

**Proof.** Let $`C=\theta g(a,l)+(1-\theta)g(a,r)-g(a,m)`$. At a log-concave parameter the smoothed density is log-concave and $`C<0`$ for every distinct triple. Equality would make its log affine on an interval, hence everywhere by spatial real analyticity, which is incompatible with integrability. Choose any failing $`a_0<b`$ in the component. The unsmoothed log density has a strict chord violation. Convergence of the smoothed density at the three fixed points gives $`C(a_0)>0`$ for all sufficiently small $`s`$. At a fixed such variance the same endpoint signs hold on an open set of triples.

For almost every triple in that open set all zeros of $`a\mapsto C(a)`$ in $`(a_0,b)`$ are simple. Here is the regularity argument. All the functions are continuously differentiable in the parameter, including after any number of spatial differentiations by the bounded Gaussian derivatives. If the three spatial partial derivatives of $`C`$ vanish, then $`g_x(a,l),g_x(a,m),g_x(a,r)`$ all equal the secant slope $`t=(g(a,r)-g(a,l))/(r-l)`$. This follows by differentiating the interpolant at its two endpoints and at the middle point. For fixed $`a,t`$, each root of $`g_x(a,x)-t`$ has finite multiplicity by analyticity and integrability. At a root of multiplicity $`d`$, the spatial derivative of order $`d-1`$ of this equation has a simple zero. Applying the implicit function theorem to these three equations puts each multiplicity stratum locally on a continuously differentiable graph of $`(l,m,r)`$ over $`(a,t)`$. Countably many such graphs cover the strata by second countability. Their images in the space of triples have three-dimensional measure zero.

On the remaining zero set of $`C`$ at least one spatial partial derivative is nonzero. This is a three-dimensional continuously differentiable manifold in $`(a,l,m,r)`$. Projection onto the triple is singular precisely where $`\partial_a C=0`$, by the tangent equation. Its critical values have measure zero by the equal-dimension case of [Sard's theorem](https://doi.org/10.1090/S0002-9904-1942-07811-6). A generic triple with the two endpoint signs therefore has a zero with $`\partial_a C<0`$. This is (1). The crossing persists on an open set of triples by the implicit function theorem, so rational positions suffice. We can choose $`a_0`$ arbitrarily close to $`b`$. Conversely (1) gives a strictly positive chord deficit on the left of the crossing by differentiation, hence a failure of global log-concavity. This proves the theorem.

Every term in (1) uses an ordinary Gaussian test or $`J`$ times such a test. The [finite-tree error bounds](return-transport.md#a-finite-tree-formula-with-an-error-bound) apply at each fixed triple and smoothing variance by composition with the constant scaling. They give absolute errors for both the values and their parameter responses. We do not currently have a proof of the opposite weak inequality for $`B`$ at every collinear triple below $`a_*`$.

## Two positions at zero smoothing

Let $`f=f_a,F=F_a`$ now denote the density and distribution function of $`Y_a`$ in entropy units. Write $`r=f'/f`$ for the score, and let
```math
 \alpha=V'/(2V),\qquad
 w(a,x)=-\partial_a F(a,x)/f(a,x),\qquad
 j(a,x)=w(a,x)-\alpha x .
```
The continuity equation from the split coupling gives $`w(a,x)=\mathbb E[\partial_a Y_a\mid Y_a=x]`$ and $`j(a,x)=\mathbb E[J\mid Y_a=x]`$ as smooth versions. For detail, differentiating expectations of test functions with compactly supported derivative yields the flux $`wf`$ by integration in space. Equivalently the derivative of $`F`$ has Fourier multiplier given by the parameter derivative of the characteristic function divided by $`-it`$ in the convention $`\phi(t)=\mathbb E e^{itY_a}`$. The centered expansion is $`O(t^2)`$ at zero and the [parameter derivative estimates](parameter-count.md#a-shrinking-complex-neighborhood-with-fourier-decay) give integrability at infinity with every fixed power of frequency, also for the rescaling from path length to entropy units. One can implement this rescaling after inversion by differentiating $`F_{X_a}(x/\mu_a)`$. This gives the needed joint smoothness, and the flux formula follows as well by testing the common tree derivative against approximations to a half-line.

At fixed rank $`u\in(0,1)`$ the position $`x(a,u)=F_a^{-1}(u)`$ has velocity $`w`$. The continuity equation $`\partial_a f=-(fw)'`$ gives the score derivative at this moving position. Primes denote spatial derivatives.
```math
 \frac{d}{da}r(a,x(a,u))=-w''-r w'=-j''-rj'-\alpha r .             \tag{2}
```

**Theorem.** An earlier failure occurs if and only if, at some $`0<a<a_*`$ and score level $`t`$, two consecutive simple roots $`x_1<x_2`$ of $`r(a,x)=t`$ satisfy
```math
 j''(a,x_2)+t j'(a,x_2)>j''(a,x_1)+t j'(a,x_1).                   \tag{3}
```
Here consecutive means there is no intervening root. If a failing component returns at $`b`$, such pairs occur arbitrarily close to $`b`$ on its left.

**Proof.** Choose $`a_0<b`$ as before. Since the score increases somewhere at $`a_0`$, an open set of ordered rank pairs $`u_1<u_2`$ has $`G(a_0)>0`$, where $`G(a)=r(a,x(a,u_2))-r(a,x(a,u_1))`$. At $`b`$ the score strictly decreases between every two distinct positions by analyticity and log-concavity. Thus $`G(b)<0`$.

We can choose the rank pair so that each tie is transverse in the parameter and its common score is a regular spatial value. To exclude ties at a critical score level, consider $`(a,z,x_1,x_2)`$ with $`r'(a,z)=0`$ and $`r(a,x_i)=r(a,z)`$. Locally on each fixed spatial multiplicity stratum, first solve for $`z`$ as a continuously differentiable function of $`a`$ by using the last vanishing spatial derivative of $`r'`$. Then solve similarly for each $`x_i`$. The resulting curves, including cases where $`z=x_i`$, map to an area-zero set under $`(F(a,x_1),F(a,x_2))`$. Countably many charts cover this exceptional set. Elsewhere on $`G=0`$ the spatial score derivatives are nonzero, so the tie surface is smooth in parameter and ranks. As before, Sard's theorem for its projection to ranks excludes all remaining ties with $`G'=0`$ for almost every rank pair.

There is consequently a tie with $`G'<0`$. In (2) the terms $`-\alpha t`$ cancel, yielding the strict inequality (3) between these endpoints. There are only finitely many preimages of the common score between the two positions by spatial analyticity, and they are all simple by our choice of pair. The differences in (3) telescope across them, so at least one consecutive pair has the same strict sign. Conversely even the existence of two distinct equal-score positions is incompatible with log-concavity for a positive analytic integrable density. This proves the assertion.

The directional inequalities (1) and (3) supply equivalent targets for excluding a return. Neither inequality has been excluded throughout the subcritical beta family.

## The largest increase of the unsmoothed score

The variance contribution has a definite sign for another observable that vanishes exactly at global log-concavity. Work in the fixed entropy coordinates and put
```math
 D(a)=\max_{l\le h}\{r_a(h)-r_a(l)\},\qquad
 e_a(x)=\partial_x\left(\frac{\partial_a f_a(x)-V'(a)f_a''(x)/2}{f_a(x)}\right).
```
Thus $`D\ge0`$, and $`D>0`$ is exactly failure of log-concavity. On a compact positive parameter interval the [two tail cutoffs](beta-right-curvature.md) confine the maximum to a fixed compact spatial interval. Indeed pairs wholly within either tail give no increase, and moving an exterior endpoint of a straddling pair to the cutoff can only increase the difference. When $`D>0`$ every maximizing pair consists of a local minimum of the score followed by a local maximum. Both are stationary. The function $`D`$ is locally Lipschitz, as a maximum on a fixed compact set of functions with bounded parameter derivatives.

At every differentiability point with $`D>0`$ and every maximizing pair $`l<h`$,
```math
 D'(a)= A(a,l,h)+e_a(h)-e_a(l),\qquad
 A(a,l,h)=\frac{-V'(a)}2\big(r_a''(l)-r_a''(h)\big)\ge0 .          \tag{4}
```
Indeed the derivative of the maximum is the fixed-pair derivative there, by taking the two one-sided difference inequalities with the pair fixed. At each endpoint $`r_a'=0`$, so $`\partial_x(f_a''/f_a)=r_a''`$ there. Substituting gives (4), with its sign following from the [strict decrease of the variance](mass-response.md#the-variance-is-strictly-completely-monotone) and the spatial second derivative tests. The signed density variation defining $`e_a`$ is the inverse transform of the [variance-subtracted split series](split-response.md#an-expansion-over-every-generation) in entropy units. Equivalently it can be obtained by differentiating the quantile-coupled tree.

A return at $`b`$ forces the following divergence for every $`a_0`$ in its failing component.
```math
 \int_{a_0}^{c}\frac{e_a(l)-e_a(h)-A(a,l,h)}{D(a)}\,da
 =\log\frac{D(a_0)}{D(c)}\ \longrightarrow\ +\infty
 \qquad(c\uparrow b).                                                \tag{5}
```
The quotient in the integral agrees almost everywhere with $`-D'/D`$ for every choice of maximizing pair and can be defined to be zero on the null exceptional set. On each compact subinterval with $`D>0`$, the logarithm is absolutely continuous. At $`b`$ continuity gives $`D(b)=0`$, proving (5).

In particular, it would suffice to bound $`e_a(l)-e_a(h)\le A(a,l,h)+k(a)D(a)`$ at one maximizing pair for almost every $`a`$ near each proposed return, with $`k\in L^1(a_0,b)`$ on that neighborhood. The term $`A`$ already has the favorable sign at every maximizing pair. Equation (5) identifies the excess of the split response that would still have to be controlled. A bound on the absolute residual alone leaves the factor $`1/D(a)`$ unresolved.

At a proposed return, the [order of the vanishing score gap](score-gap-residues.md) determines the coefficient of the simple pole in (5). The [split recursion](integrating-split-response.md) gives an absolutely integrable remainder after subtraction of finitely many Taylor coefficients from each generation. The coefficient of the full pole is still uncontrolled below the critical parameter.
