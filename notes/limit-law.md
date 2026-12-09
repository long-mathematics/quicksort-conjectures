# The limiting comparison law

**Later result.** [Paper 4](../output/pdf/quicksort-shape.pdf) gives a computer-assisted proof of strict log-concavity and unimodality. The earlier numerical tests below are retained for comparison.

These are research notes. The arguments labeled **draft** have not been peer reviewed. They address questions as stated in the cited sources. No priority claim is intended. All logs are natural.

For classical random-pivot QuickSort with distinct keys, let $`Z`$ be the limit in law of the centered comparison count divided by $`n`$. Write $`F`$ for its CDF, $`f`$ for the density, and $`\psi(t)=\mathbb E e^{tZ}`$. With independent copies $`Z_1,Z_2`$ and independent uniform $`U`$ on $`(0,1)`$,

```math
Z\overset d= U Z_1 + (1-U)Z_2 + g(U),\qquad
g(u)=1+2u\log u+2(1-u)\log(1-u).
```

The mean is zero and all real exponential moments exist. [Fill and Hung, §1](https://arxiv.org/pdf/1903.07775) collect the definitions and earlier references. [Fill and Janson](https://arxiv.org/abs/math/0005235) proved strict positivity, smoothness and rapid decay of $`f`$ and its derivatives, with the integral identity used below. Their [fixed point classification](https://arxiv.org/abs/math/0005236) also treats solutions outside the centered, integrable setting. [Zacharovas, Theorem 1](https://arxiv.org/abs/1605.04018) proves exponential decay of the characteristic function, hence analyticity of $`f`$ in a strip.

## 1. The left tail at bounded logarithmic error

**Question.** [Janson, Theorem 1.1](https://arxiv.org/pdf/1508.07230) and [Fill and Hung, Theorems 1.1–1.2](https://arxiv.org/pdf/1808.00643) give bounds differing by $`\log\log x`$ on the double-log scale. [Fill and Hung, explicit open problem, p. 5, (1.19)–(1.20)](https://arxiv.org/pdf/1903.07775#page=5) ask to remove that loss in the lower bounds. Put

```math
a=2\log 2-1,\qquad \Gamma=\frac{\log 2}{a},\qquad L(x)=F(-x).
```

**Draft proposition.** For $`h(x)=f(-x)`$ and for $`h(x)=\sup_{s\ge x}|L^{(k)}(s)|`$ for each fixed integer $`k\ge0`$,

```math
\log[-\log h(x)] = \Gamma x + O(1) \qquad (x\to\infty).
```

**Proof.** The cited upper bounds give $`h(x)\le\exp(-c e^{\Gamma x})`$ for some $`c>0`$ depending on the choice of $`h`$. The key to a matching lower bound is to let the tolerance depend on the recursion step.

Define $`m(t)=\min(1,\min_{0\le y\le t}f(-y))`$, positive for each finite $`t`$. For $`t\ge1`$ and $`0<\delta\le a/2`$, we claim that for some absolute $`b\in(0,1)`$,

```math
m(t+a-\delta)\ge b\delta^{3/2}m(t)^2.
```

Consider $`t<y\le t+a-\delta`$ and restrict the split to $`|u-1/2|\le d\sqrt\delta`$, where $`d>0`$ can be taken as $`1/6`$, so that $`1/3\le u\le2/3`$ and $`0\le g(u)+a\le\delta/2`$. Indeed $`g''(u)\le9`$ on this interval and Taylor's theorem applies at the minimum. Then $`s=y+g(u)`$ lies in $`[t-a,t-\delta/2]`$. By symmetry of the split and conditioning on the first child, the density identity reads

```math
f(-y)=\int_0^1\int_{\mathbb R}
f(-z) f\left(-\frac{y+g(u)-uz}{1-u}\right)\frac{dz\,du}{1-u}.
```

On $`|z-s|\le\delta/8`$, both $`z`$ and $`(s-uz)/(1-u)`$ lie in $`[0,t]`$ since $`u/(1-u)\le2`$. The retained rectangle in coordinates $`(u,z-s)`$ has area $`d\delta^{3/2}/2`$. For $`y\le t`$ the previous minimum suffices, proving the claim after decreasing $`b`$ if necessary.

Set $`t_0=1`$, $`\delta_j=a2^{-j-1}`$ and $`t_j=t_{j-1}+a-\delta_j`$ for $`j\ge1`$. For $`A(t)=-\log m(t)`$ the claim yields

```math
2^{-j} A(t_j) \le A(1)+\sum_{i=1}^j 2^{-i}\big[-\log b + \tfrac32\log(1/\delta_i)\big] \le C.
```

The series converges while $`1+ja-a/2\le t_j\le 1+ja`$. For the first $`j`$ with $`t_j\ge x`$, we have $`2^j=O(e^{\Gamma x})`$. Consequently $`f(-x)\ge\exp(-C' e^{\Gamma x})`$ for every sufficiently large $`x`$. Integrating on $`[x,x+1]`$ gives the same type of lower bound for $`L(x)`$ with a changed constant.

For each fixed $`k\ge1`$, choose a constant $`D>0`$ with $`c_0 e^{\Gamma D}>C_0`$, where $`e^{-C_0 e^{\Gamma x}}\le L(x)\le e^{-c_0 e^{\Gamma x}}`$. In the forward difference of order $`k`$ with spacing $`D`$ the sum of the absolute contributions of all terms after the first is bounded by $`(2^k-1)L(x+D)=o(L(x))`$. By iterating the fundamental theorem of calculus,

```math
D^k\sup_{s\ge x}|L^{(k)}(s)|\ge |\Delta_D^k L(x)| \ge L(x)/2
```

for large $`x`$. This completes the proof.

**Boundary of the result.** It leaves open whether the bounded term converges to a constant, as predicted by Knessl and Szpankowski, and does not supply pointwise signs or pointwise lower bounds for higher derivatives. The later [stopped-tree argument](left-derivatives.md) addresses the pointwise question.

## 2. Infinite divisibility

[Fill’s 2016 BIRS slides](https://archive.birs.ca/files/2016/16w5048/files/Fill.pdf#page=46) ask if $`F`$ is infinitely divisible. [Hennequin (1989), p. 332](https://www.numdam.org/item/ITA_1989__23_3_317_0.pdf#page=17) already tabulates a negative twelfth limiting cumulant. Here is an independent, exact check and the implication. This is a consequence of existing moment information.

**Answer.** No. If $`Z`$ were a sum of $`m`$ i.i.d. variables with common law $`Y_m`$, their MGFs would be finite and near zero would satisfy $`\mathbb E e^{tY_m}=\exp((\log\psi(t))/m)`$. Taking the coefficient of degree 12 gives

```math
0\le m\mathbb E Y_m^{12}=\kappa_{12}(Z)+O(m^{-1}).
```

This contradicts the following certificate as $`m\to\infty`$. The argument avoids any assumption about the representation of a Lévy measure.

**Arithmetic certificate.** Write $`B(t)=e^{2\gamma_E t}\Gamma(1+2t)\psi(t)=\sum b_i t^i`$, using the Euler constant $`\gamma_E`$ and the gamma function here. Then $`b_0=1,b_1=0`$. Set $`P_r(v)=\prod_{j=1}^r(j+2v)`$, with $`P_0=1`$. Substitution in the fixed point equation gives

```math
e^{-t}B(t)=\int_0^1 B(ut)B((1-u)t)K(ut,(1-u)t;u)\,du,
```

```math
K(v,w;u)=\frac{\Gamma(1+2v+2w)}{\Gamma(1+2v)\Gamma(1+2w)}u^{2v}(1-u)^{2w}.
```

For fixed $`i,j`$, the contribution of $`b_i b_j`$ in degree $`n`$ on the right is the sum over $`p+q=n-i-j`$, $`p,q\ge0`$, of

```math
[v^p w^q]\frac{P_{i+p}(v)P_{j+q}(w)}{P_{n+1}(v+w)}.
```

Indeed, the powers of $`u`$ and $`1-u`$ from substitution have exponents $`i+p`$ and $`j+q`$. Integrating these against $`K(v,w;u)`$ gives the displayed rational function by the beta integral. Coefficient extraction and integration commute by domination on small complex disks about zero, for instance by a multiple of $`[u(1-u)]^{-1/2}`$. The terms involving $`b_n`$ give $`2b_n/(n+1)`$ on the right and $`b_n`$ on the left, determining each $`b_n`$ for $`n\ge2`$.

The Taylor series of $`\log\Gamma`$ now gives

```math
\kappa_{12}(Z)=12![t^{12}]\log B(t)-2^{12}11!\zeta(12)
=\frac{76372354431694636659849988531}{466996528845000000}-2^{12}11!\zeta(12).
```

The [standard-library Python certificate](../scripts/check_cumulant.py) uses rational arithmetic for all comparisons, enclosing $`\zeta(12)`$ between its first 100 terms and that sum plus $`1/(11\cdot100^{11})`$. It verifies $`-0.860<\kappa_{12}(Z)<-0.859`$. Run it with assertions enabled.

**Stronger audited claim.** For every integer $`m\ge2`$, the limit law fails to be an $`m`$-fold convolution of a single probability law. This is stronger than failure of infinite divisibility. The [second audit](../audit/limit-law.md) derives a different recurrence for the rational cumulant parts, constructs integer polynomials whose squares would have negative expectation under the putative roots, and proves coverage of all orders. See the [exact verifier](../scripts/check_roots.py). [Section 5](#5-poisson-convolution-factors) constructs independent summands with different laws.

## 3. Right tail and density shape

The [companion right-tail proof attempt](right-tail.md) treats the density, survival probability and MGF at positive infinity. Section 6 also attempts the pointwise right-derivative conjectures. The references and normalizations for these predictions are given there.

The [BIRS problem list](https://archive.birs.ca/files/2016/16w5048/files/Fill.pdf#page=46) distinguishes unimodality, strong unimodality (log-concavity of the density), and the number of sign changes of derivatives. [Fill and Hung, Remark 1.3(b)](https://arxiv.org/pdf/1808.00643#page=3) give precise derivative conjectures. The numerical work in this note did not resolve unimodality or log-concavity. The all-orders sign-change question has a negative answer in its strongest form, as explained below. Analyticity rules out plateaus and accumulation of critical points on compact intervals. It does not by itself exclude oscillation in the tails.

At least $`k`$ sign changes of $`f^{(k)}`$ follow from rapid decay for every $`k\ge1`$. If there were only $`m<k`$ changes at points $`r_j`$, the polynomial $`P(x)=\prod_{j=1}^m(x-r_j)`$ would make $`P f^{(k)}`$ of one sign and nonzero on an interval. Yet its integral vanishes by $`k`$ integrations by parts.
**The minimum cannot be attained at every order.** By [Kwaśnicki and Simon, Corollary 1.4](https://arxiv.org/pdf/1910.07752#page=3), a probability density that is bell-shaped in the sense of exactly $`k`$ changes at every derivative order $`k`$ has an infinitely divisible law. Section 2 excludes this. In fact, if an order has more than the minimum number of changes, then so does every higher order. Choose alternating nonzero values at increasing points, add a point far out on either side where the absolute value is smaller than at the adjacent point, and apply the mean value theorem on each intervening interval. This adds at least one change on differentiation. Thus the excess persists. This argument does not identify the first exceptional order, and says nothing against ordinary unimodality or log-concavity.

The distinction is relevant to how one reads older conjectures. Fill asked broadly about changes of sign. The strict bell-shape property is a precise strengthening of that question, not a conjecture attributed to him here. For the general cumulant formula see [Hoffman and Kuba, Theorem 6](https://arxiv.org/pdf/1906.08347), crediting Hennequin's thesis.

## 4. A numerical test of the two remaining shape questions

The [diagnostic](../code/shape.py) iterates the characteristic-function fixed point from a centered Gaussian of matching variance. It uses the substitution $`u=v^4/2`$ and symmetry for the split integral, Gauss–Legendre quadrature, cubic spline interpolation and Simpson inversion with multipliers $`1,-it,(-it)^2`$. The two [runs](../results/shape.txt) locate a candidate mode near $`-0.271636`$, with density about $`0.679237`$. Both report one sampled sign change of the first derivative and negative sampled $`(\log f)''`$ at all 671 grid points from $`-1.7`$ through $`5`$.

Neither conclusion is certified between samples or outside the grid. A direct attempt to bootstrap log-concavity stalls at the random split. For each fixed split, convolution and scaling preserve log-concavity, but the resulting densities have different shifts and scales. On mixing, the log-curvature is the posterior mean of the component log-curvatures **plus** the posterior variance of the component scores. This follows by differentiating the log of the mixture twice. To prove the desired sign one needs to control that nonnegative variance. Even the right-tail derivative equivalents cancel at leading order in $`f''/f-(f'/f)^2`$.

For a further analytical step on the other side, see [the left-tail refinement](left-refinement.md). Its periodic correction could be constant. The [pointwise derivative proof](left-derivatives.md) does not assume constancy. The [sign-change note](sign-changes.md) proposes $`s_{11}\ge13`$ and diverging excess, with numerical evidence of an earlier exception.

## 5. Poisson convolution factors

**Theorem (9 December 2026).** Let $`Z`$ be the ordinary limiting Quicksort variable. Fix a nonzero real jump size $`c`$. There exist a positive intensity $`\lambda`$, a Poisson variable $`N_\lambda`$ of that intensity and an independent random variable $`Y`$ such that
```math
 Z\ \stackrel{d}{=}\ Y+cN_\lambda
```
if and only if $`0<c<1`$. For each such $`c`$ the admissible intensities form a closed interval $`[0,\lambda_*(c)]`$ with positive, finite upper endpoint. For sufficiently small positive intensity the remainder has an everywhere positive density. This answers the unequal-summands question for ordinary Quicksort. The proof uses the computer-assisted bounds of [Paper 4](../papers/shape/main.tex).

### A Fourier estimate from the split recursion

Write $`\psi(z)=\mathbb E e^{zZ}`$, $`K(t)=\log\psi(t)`$, $`C(t,y)=\psi(t+iy)/\psi(t)`$, $`h(y)=(1+y^2/42)^{-5}`$, $`m=2e^t/t`$ and $`d(y)=\min(y^2,1)`$. For every $`0<\gamma<1`$ there is $`b>0`$ such that
```math
 |C(t,y)|\le 2h(y)\exp\{-b e^{\gamma t}d(y)\}
 \qquad(t\ge 0,\ y\in\mathbb R).                                      \tag{5.1}
```
By conjugate symmetry it suffices to take $`y\ge0`$. The bounds used below are the contour inequality, the real split estimates and the global bound $`|C(t,y)|\le h(y)`$ in [Paper 4, Sections 3–4](../papers/shape/main.tex). Put $`a=t/2`$, $`z=t+iy`$ and write $`w_t(v)=m W_t(v)`$ for its probability density on $`[0,a]`$. For $`t\ge6.5`$ the contour inequality gives
```math
 |C(t,y)|\le \frac{t}{|z|}\int_0^a w_t(v)|C(t-v,y)|\,dv
                    +3e^t W_t(a)h(y).
```
Indeed the vertical convolution of the two bounds $`h`$ is at most $`3yh(y)`$, $`y/|z|\le1`$, and the exponential coefficient is $`e^t W_t(a)`$. Also $`W_t(v)\le e^{-.52mv}`$ for $`0\le v\le1`$ and $`W_t(v)\le e^{-.52m}`$ for $`1\le v\le a`$.

Let $`A=b e^{\gamma t}`$, with $`0<b\le1`$. For $`t`$ sufficiently large we have $`\gamma A\le .26m`$. The ratio of the candidate envelopes in (5.1) at $`t-v`$ and $`t`$ is at most $`e^{\gamma A d(y)v}`$. Thus the horizontal integral over $`0\le v\le1`$, divided by the candidate envelope and using that bound up to time $`t`$, is at most $`1+O(A d(y)/m)`$ before applying $`t/|z|`$. In fact $`e^u-1\le u e^u`$ and
```math
 \int_0^1 mv e^{-.52mv+\gamma A v}\,dv\le \frac{1}{.26^2m}.
```
The rest of the integral and the vertical term, divided by the candidate envelope, are bounded together by $`O((tm+e^t)e^{-.52m+A})`$ using $`|C|\le h`$. These constants are uniform in $`y`$ and $`b\le1`$.

For $`t\ge1`$ one has $`1-t/|z|\ge d(y)/(4t^2)`$, by monotonicity in $`y`$ and the elementary bound $`1-(1+u)^{-1/2}\ge u/4`$ on $`[0,1]`$. At equality with the candidate envelope the global bound $`h`$ forces $`A d(y)\ge\log 2`$, hence $`d(y)\ge (\log 2)e^{-\gamma t}`$. The horizontal error $`O(A d(y)/m)`$ is $`o(d(y)/t^2)`$ since $`e^{\gamma t}t^2/m\to0`$. The vertical and long-segment error is also $`o(d(y)/t^2)`$, uniformly at such equality points. Choose $`T`$ large enough for these two errors together to be strictly smaller than $`d(y)/(4t^2)`$ whenever $`t\ge T`$, uniformly in $`b\le1`$. Then take $`b`$ small enough that $`b e^{\gamma T}<\log 2`$. The global bound gives a strict initial inequality for $`0\le t\le T`$. For each fixed $`y`$, a first equality at any later time contradicts the contour bound just derived, since all earlier horizontal arguments already satisfy (5.1). This proves (5.1) at every frequency.

### Positivity of the inverse convolution

Fix $`0<c<1`$. For $`\lambda\ge0`$ define
```math
 g_\lambda(x)=e^\lambda\sum_{n=0}^\infty
                       \frac{(-\lambda)^n}{n!} f(x-cn).
```
This converges uniformly and in $`L^1`$, since $`f`$ is bounded and is a probability density. Its integral is one. The series converges also in each fixed exponentially weighted $`L^1`$ space, by summing absolute values against $`e^{tx}`$, and its bilateral Laplace transform is $`\psi(z)\exp[-\lambda(e^{cz}-1)]`$. Multiplication by the transform of $`cN_\lambda`$ recovers $`\psi`$. It remains to establish positivity.

Fix any finite $`L>0`$. Write $`\mu(t)=K'(t)`$ and $`x_\lambda(t)=\mu(t)-\lambda c e^{ct}`$. Tilted Fourier inversion gives
```math
 2\pi\sqrt m\,e^{t x_\lambda(t)-K(t)+\lambda(e^{ct}-1)}
   g_\lambda(x_\lambda(t))
 =\sqrt m\int_{\mathbb R} e^{-iy\mu(t)} C(t,y)
  \exp\{-\lambda e^{ct}(e^{icy}-1-icy)\}\,dy.                        \tag{5.2}
```
Absolute convergence at fixed $`t`$ follows from $`h\in L^1`$. At $`y=q/\sqrt m`$, the first two factors converge to $`e^{-q^2/2}`$ by the [positive-tilt Gaussian limit](../papers/shape/curvature.tex). Equivalently, the scaled centered tilted densities converge pointwise to the standard Gaussian by the density expansion there, hence converge in $`L^1`$ by Scheffé's lemma. The last factor tends to one, uniformly for $`0\le\lambda\le L`$ at fixed $`q`$, since $`e^{ct}/m\to0`$.

To dominate the integral choose $`c<\gamma<1`$. For all $`y`$ we have $`1-\cos(cy)\le 2d(y)`$. For sufficiently large $`t`$ the modulus of the last factor is at most $`\exp[\tfrac12 b e^{\gamma t} d(y)]`$ uniformly in $`\lambda\le L`$. On $`|y|\le 15/8`$, take the geometric mean of (5.1) and Paper 4's $`|C(t,y)|\le H_0(\sqrt m\,|y|)`$, where $`H_0`$ is bounded and decays as $`q^{-4}`$. The modulus of the full integrand in scaled coordinates is at most $`\sqrt{2H_0(|q|)}`$, an integrable bound. On $`|y|>15/8`$ use (5.1) directly. The scaled integral of the modulus there is at most $`2\sqrt m\,\|h\|_1\exp[-b e^{\gamma t}/2]`$, which tends to zero. In particular frequencies where $`e^{icy}=1`$ are covered. Dominated convergence, also along arbitrary sequences $`\lambda(t)\in[0,L]`$, shows that (5.2) tends uniformly to $`\sqrt{2\pi}`$. Consequently $`g_\lambda(x)>0`$ for all sufficiently large $`x`$, uniformly on $`[0,L]`$. Indeed $`x_\lambda(t)\to\infty`$ since $`\mu(t)\sim m`$, and for any common starting time $`T`$ its continuous image contains $`[\mu(T),\infty)`$.

For the left tail write $`\ell=\log f`$. Its derivative is decreasing by strict log-concavity. It tends to $`+\infty`$ at $`-\infty`$ because a bounded upper slope would give a lower exponential bound on $`f`$ there, contradicting finiteness of all negative exponential moments. Concavity gives $`f(x-cn)/f(x)\le e^{-cn\ell'(x)}`$. Therefore
```math
 \left|e^{-\lambda}g_\lambda(x)/f(x)-1\right|
 \le \exp\{\lambda e^{-c\ell'(x)}\}-1.
```
The right side tends to zero uniformly for $`\lambda\le L`$. On the remaining compact spatial interval, $`f`$ has positive minimum and $`g_\lambda\to f`$ uniformly as $`\lambda\downarrow0`$ by its defining series. The same sufficiently small $`\lambda>0`$ now works on the entire real line. The law with density $`g_\lambda`$ and an independent $`cN_\lambda`$ give the asserted decomposition.

### Sharp jump range and limiting intensity

Independence under exponential tilting implies $`K''(t)\ge \lambda c^2 e^{ct}`$ for every real $`t`$ whenever $`cN_\lambda`$ is a factor. Equivalently, the difference is the tilted variance of the remainder, whose exponential moments exist by the factorization. Paper 4 gives $`K''(t)\sim2e^t/t`$ at $`+\infty`$ and $`K''(t)\to0`$ at $`-\infty`$. These exclude $`c\ge1`$ and $`c<0`$, respectively. [Variance estimates](../papers/shape/extensions.tex)

For fixed $`0<c<1`$, lowering the intensity is always possible by splitting the independent Poisson variable. All intensities are bounded by $`K''(0)/c^2`$. The set is closed because $`g_\lambda`$ depends continuously on $`\lambda`$ in the uniform norm, and uniqueness of characteristic functions makes nonnegativity of this density necessary and sufficient. This proves the interval assertion. At $`\lambda_*(c)`$ the density vanishes at some finite point. Otherwise the two uniform tail bounds above, applied with $`L>\lambda_*(c)`$, and the compact minimum would give positivity at a larger intensity. This argument determines the admissible jump sizes. It gives an implicit characterization of the upper intensity for each size.

### Two independent summands with densities

For every $`0<c<1`$ and all sufficiently small $`\theta>0`$, one can also take an independent summand with Laplace transform
```math
  \exp\left(\theta\int_0^c(e^{zu}-1)\frac{du}{u}\right).
```
This is $`c`$ times a generalized Dickman variable, the sum of the points of a Poisson process of intensity $`\theta\,du/u`$ on $`(0,c)`$. Both summands have densities. The scale-invariant Poisson representation is described by [Bhattacharjee and Molchanov](https://arxiv.org/abs/1911.06229).

To prove the factorization, truncate its intensity to $`[\epsilon,c]`$, with $`0<\epsilon<c`$, and put $`P_\epsilon(z)=\theta\int_\epsilon^c(e^{zu}-1)\,du/u`$. This gives a compound Poisson variable. The inverse convolution with the Quicksort density has transform $`\psi(z)e^{-P_\epsilon(z)}`$. As in the Poisson case, a signed density with this transform is obtained by the exponential series of convolutions with the finite jump measure, with alternating signs and the normalizing factor $`\exp(\theta\log(c/\epsilon))`$. For fixed $`\epsilon`$ the series converges in every exponentially weighted $`L^1`$. We establish uniform bounds for $`0<\epsilon<c`$ and $`0\le\theta\le1`$ before choosing $`\theta`$.

For positive tilts use $`x(t)=\mu(t)-P_\epsilon'(t)`$. The additional factor in the integral on the right of (5.2) is now
```math
 \exp\left[-\theta\int_\epsilon^c e^{tu}(e^{iyu}-1-iyu)\frac{du}{u}\right].
```
At $`y=q/\sqrt m`$ the exponent is $`O(q^2e^{ct}/m)`$, uniformly in $`\epsilon,\theta`$. To bound its real part use $`1-\cos(yu)\le2d(y)`$ for $`u\le c<1`$ and write $`e^{tu}=1+(e^{tu}-1)`$. In the first term split the integral at $`u=1/|y|`$, using $`1-\cos(yu)\le (yu)^2/2`$ below and $`\le2`$ above. The second term uses $`(e^{tu}-1)/u\le t e^{ct}`$. The modulus is consequently at most
```math
 C(1+|y|)^2\exp[2ct e^{ct}d(y)] .
```
The exponential is absorbed by half of (5.1) for large $`t`$, and $`h(y)(1+|y|)^2`$ is integrable. The same scaled dominated convergence proof gives eventual positivity uniformly on the right. Here $`0\le P_\epsilon'(t)\le ce^{ct}=o(m)`$, so all large spatial arguments are covered.

On the left choose $`t=-s`$, $`x=\mu(-s)`$ and $`y=q\sqrt s`$. The extra integrand factor is $`\exp[-\theta\int_\epsilon^c e^{-su}(e^{iyu}-1)\,du/u]`$. The absolute value of its exponent is at most $`|y|/s`$, so it tends to zero at fixed $`q`$. The modulus of the factor is at most
```math
 \exp\left(\int_0^\infty e^{-su}(1-\cos(yu))\frac{du}{u}\right)
   =(1+y^2/s^2)^{1/2}\le(1+q^2)^{1/2}\qquad(s\ge1),
```
where differentiating in $`y`$ evaluates the integral. [Paper 4's left local limit](../papers/shape/dual.tex) gives $`|C(-s,q\sqrt s)|\le C_j(1+|q|)^{-j}`$ for each fixed $`j`$ and $`s\ge1`$. At the [tilted mean](../papers/shape/extensions.tex), along any sequence where $`v(s)\to v`$, the centered characteristic function tends to $`e^{-vq^2/2}`$ with $`0.521\le v\le0.583`$. Dominated convergence with $`j=4`$ shows that the scaled inversion integral has a positive limit on each such subsequence, uniformly in the cutoff and intensity parameter. Since $`\mu(-s)`$ is continuous and decreases to $`-\infty`$, this covers a common left half-line.

On the common compact remainder, Fourier inversion at $`t=0`$ gives uniform convergence of the signed densities to $`f`$ as $`\theta\downarrow0`$, independently of $`\epsilon`$. Indeed $`|P_\epsilon(iy)|\le\theta c|y|`$ pointwise and $`h(y)C(1+|y|)^2`$ dominates the absolute integrands. The positive compact minimum gives a single $`\theta_0>0`$ for which every truncated inverse is a probability density whenever $`0\le\theta\le\theta_0`$.

Finally send $`\epsilon\downarrow0`$ at such a fixed $`\theta>0`$. The characteristic functions of the remainders converge to $`\psi(iy)\exp[-\theta\int_0^c(e^{iyu}-1)\,du/u]`$, continuously at zero. Lévy's continuity theorem gives a probability law, and the same integrable majorant gives it a continuous density. The sum of the Poisson points is finite almost surely since its expectation is $`\theta c`$. It has an absolutely continuous law: on the event of at least one jump in $`[\epsilon,c]`$, conditioning on their number gives a continuous jump density convolved with the independent smaller-jump law. The excluded event has probability $`(\epsilon/c)^\theta\to0`$. The product of the two characteristic functions is $`\psi(iy)`$, proving the independent representation.
