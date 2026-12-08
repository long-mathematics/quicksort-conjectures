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

**Stronger audited claim.** For every integer $`m\ge2`$, the limit law fails to be an $`m`$-fold convolution of a single probability law. This is stronger than failure of infinite divisibility. The [second audit](../audit/limit-law.md) derives a different recurrence for the rational cumulant parts, constructs integer polynomials whose squares would have negative expectation under the putative roots, and proves coverage of all orders. See the [exact verifier](../scripts/check_roots.py). The claim allows the possibility of a decomposition into nonidentically distributed summands.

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
