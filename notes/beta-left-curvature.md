# Eventual left-tail log-concavity for every positive Dirichlet parameter vector

**Research note · 8 December 2026.** Proposed proof awaiting independent review. All estimates are asymptotic. This argument gives no numerical cutoff for global log-concavity.

Let $`b\ge2`$ be fixed and $`U=(U_1,\dots,U_b)`$ have the Dirichlet law with parameter vector $`\boldsymbol\alpha=(\alpha_1,\ldots,\alpha_b)\in(0,\infty)^b`$. Set
```math
 H=-\sum_i U_i\log U_i,\qquad \mu=\mathbb E H,\qquad
 a=\log b-\mu,\qquad
 A_0=\sum_i\alpha_i,\qquad C=\frac{\Gamma(A_0)}{\prod_i\Gamma(\alpha_i)}.
```
Write $`X`$ for the centered path-length limit in [Broutin and Holmgren, Theorem 2.1](https://arxiv.org/pdf/1102.2541#page=6). We study its reflected and rescaled version
```math
 Z=-\mu X\ \stackrel d=\ H-\mu+\sum_i U_i Z_i
```
where the $`Z_i`$ are independent copies of $`Z`$ independent of the split. For unequal parameters one may randomly permute the coordinates for the split-tree model. This leaves the fixed-point equation in law unchanged, so we use the original order for all integrals. Thus the **right** tail of $`Z`$ is the **left** tail of $`X`$. Let $`g`$ be the density of $`Z`$.

**Theorem.** There is a positive, increasing, strictly convex $`C^2`$ function $`I`$ on the line with $`I(x+a)=bI(x)`$. Write $`s=I'(x)`$ and $`v=s/I''(x)`$. Then $`\delta\le v\le 1-\delta`$ for some $`\delta>0`$, and as $`x\to+\infty`$,
```math
 \begin{aligned}
 g(x)&\sim\frac{b^{A_0/(b-1)}}{2\pi C^{1/(b-1)}}
 \sqrt{\frac{1-v}{v}}\,s\, e^{-I(x)},\\
 \Pr(Z>x)&\sim g(x)/s,\qquad
 g^{(j)}(x)\sim(-s)^j g(x)\quad (j\ge1\ \text{fixed}),\\
 -(\log g)''(x)&\sim I''(x)=s/v .
 \end{aligned}
```
These conclusions and the positive margin $`\delta`$ are uniform for $`\boldsymbol\alpha`$ in any compact subset of $`(0,\infty)^b`$. Here $`I,s,v,\mu,a,C`$ depend on the parameters. No assertion is made that the periodic function $`e^{-x\log b/a}I(x)`$ is nonconstant.

In particular, on every compact interval of positive $`\operatorname{Beta}(\alpha,\alpha)`$ parameters there is a **common left cutoff** below which the log density of $`X`$ has strictly negative second derivative for every parameter in the interval. For example $`\alpha=2`$ gives $`\mu=7/12`$, $`a=\log2-7/12`$ and $`C=6`$. The sign of $`(\log g)''`$ on a bounded interval and the opposite tail require separate arguments.

The proof develops the auxiliary transform in Paper 4, [Section 7](../papers/shape/dual.tex) and [Section 8](../papers/shape/extensions.tex). Choosing the largest Dirichlet parameter as a reference makes all child power weights decreasing or constant and the parent power weight increasing. The resulting monotonicity forces concentration. Reweighting the average of independent copies then gives a Gaussian limit even when the powers are nonintegral. The proof below does not assume any curvature bound for $`g`$.

## 1. Real estimates and uniformity

Fix a compact parameter set as above. Constants may depend on that set and on $`b`$. Put
```math
 k(s)=\log\mathbb E e^{sZ},\qquad \kappa=\mu/\log b\in(0,1).
```
Both $`\kappa`$ and $`1-\kappa`$ are bounded away from zero by continuity and nonconstant entropy. We use the [split-tree exponential moment and Fourier bounds](split-shape.md). On compact tilt intervals these bounds are uniform here. Indeed the Dirichlet laws vary continuously, the toll is bounded and $`\mathbb E\sum_i U_i^2`$ is uniformly less than one. The quadratic transform bound there works with common constants by compactness, including in the Taylor estimate at zero. The finite tree approximations have uniformly small mean-square tails. This gives weak continuity in the parameter, and uniform exponential moments imply joint continuity of all transform derivatives on compact sets. In particular the tilted variances have positive minima there. The probability of two weights exceeding a small fixed constant is also bounded below uniformly, so the same Fourier contraction is uniform. In particular $`g`$ is positive, analytic and rapidly decreasing with all derivatives.

We need the estimate
```math
 k(s)=(1-\kappa)s\log s+O(s)\qquad(s\ge1).
 \tag{1}
```
For clarity, the upper bound follows by comparing with $`B(s)=(1-\kappa)s\log s+Ds-1`$ above one. Arrange $`k(r)\le(1-\kappa)r\log r+Dr+1/(2b)`$ for $`0\le r<1`$ by a large $`D`$, using continuity at zero. At a first contact above a large fixed threshold the exponent in the split integral minus $`B(s)`$ is at most
```math
 s(\kappa H-\mu)+1-\#\{i:sU_i\ge1\}+1/2.
```
With at least two large children this is negative. With just one, $`H=o(1)`$ uniformly and it is again negative. The threshold is independent of $`D`$, so a large $`D`$ covering the initial compact range excludes any contact.

For the lower bound restrict to a ball of radius proportional to $`s^{-1/2}`$ around the balanced split in the simplex. The Dirichlet density there is bounded below uniformly, and the entropy deficit is quadratic. Convexity gives $`\sum_i k(sU_i)\ge b k(s/b)`$. Thus for $`s\ge b`$,
```math
 k(s)\ge b k(s/b)+as-\tfrac{b-1}2\log s-O(1).
```
Divide by $`s`$ and iterate down to $`[1,b]`$. The error is bounded by a convergent sum of order $`\sum_{j\ge0}(1+j)b^{-j}`$ and $`a=(1-\kappa)\log b`$, proving (1).

## 2. The original tilted laws

Under the tilt $`e^{sZ-k(s)}`$ let $`w_s`$ be the split law. Relative to the original split its density is
```math
 \exp\{s(H-\mu)+\textstyle\sum_i k(sU_i)-k(s)\}\le e^{s(H-\mu)}
```
by convexity and $`k(0)=0`$. Given the split, the independent child laws have tilts $`sU_i`$. Fix $`0<\rho<1`$ close enough to one that $`\max U_i>\rho`$ implies $`H<\mu/2`$ throughout the parameter set. Hence
```math
 w_s(\max U_i>\rho)\le e^{-c s}\qquad(s>0)
 \tag{2}
```
with $`c=\frac12\min\mu>0`$.

**Fourier domination.** Write $`\phi_s(y)=\mathbb E e^{(s+iy)Z-k(s)}`$. There are constants $`c_1,d>0`$ such that for $`s\ge1`$ and $`z\ne0`$,
```math
 |\phi_s(sz)|\le e^{-c_1 s D(z)-d L_0(z)},
 \qquad D(z)=\min(z^2,|z|),\quad L_0(z)=\min(z^2,1).
 \tag{3}
```
Choose $`0<\epsilon<1/b`$ so on $`\{\max U_i\le\rho\}`$ at least two weights are at least $`\epsilon`$. By (2) this event has probability at least $`q>0`$ for $`s\ge1`$. On $`1\le s\le 1/\epsilon`$ use uniform Taylor bounds near frequency zero, the strict characteristic function gap away from zero on compact bands, and uniform exponential decay at infinity. Choose $`d`$ sufficiently small and then $`c_1`$ sufficiently small for strict inequality on this initial range.

For a small child scale $`0\le t<1`$ one has
```math
 |\phi_t(tz)|e^{c_1 t D(z)}\le e^{C_1 c_1 L_0(z)}
```
for a fixed $`C_1`$. For $`|z|\le1`$ this is immediate. For $`|z|>1`$ use $`|\phi_t(tz)|\le1`$ up to a fixed large $`|tz|`$ and the compact-tilt exponential bound beyond. At any first later contact in (3), with $`z`$ fixed, use the product bound from the conditional child laws. At least one child scale is at least one, and with probability at least $`q`$ there are two. The ratio to the claimed bound is at most
```math
 e^{bC_1 c_1 L_0(z)}(1-q+q e^{-d L_0(z)})<1
```
after decreasing $`c_1`$ since $`1-e^{-d u}\ge u(1-e^{-d})`$ for $`0\le u\le1`$. This proves (3). In particular the characteristic functions after multiplying the centered tilted variables by $`\sqrt s`$ are bounded in modulus by $`\exp[-c_1\min(y^2,|y|)]`$ at frequency $`y`$.

Since $`|\phi_s(sz)|=1-s^2 k''(s)z^2/2+o(z^2)`$ for fixed $`s`$, comparing quadratic terms in (3) also gives
```math
 s k''(s)\ge 2 c_1\qquad(s\ge1).
 \tag{4}
```

## 3. A second exponential family

To accommodate unequal parameters choose
```math
 \alpha=\max_i\alpha_i,\qquad \beta_i=\alpha_i-\alpha\le0,\qquad
 \gamma=A_0-\alpha>0.
```
Define
```math
 A(s)=s^{\alpha-1}\exp(k(s)-s\log s),\quad s>0,\qquad
 W(t)=\int_0^\infty e^{ts}A(s)\,ds,\quad L(t)=\log W(t).
```
By (1) this integral and all its derivatives exist for every real $`t`$. Let $`S_t`$ have density $`e^{ts}A(s)/W(t)`$. Substitution $`s_i=sU_i`$ into the fixed point gives exactly
```math
 s^\gamma A(s)=C e^{-\mu s}(A_1*\cdots*A_b)(s),\qquad
 A_i(s)=s^{\beta_i}A(s).
 \tag{5}
```
Indeed the product of the powers $`s_i^{\alpha_i-1}`$ and the simplex Jacobian gives $`s^{A_0-1}\prod_i U_i^{\alpha_i-1}`$ and $`-\sum_i s_i\log s_i=-s\log s+sH`$. For a positive random variable $`D`$, its law weighted by the power $`p`$ means the probability measure obtained by multiplying that law by $`x^p/\mathbb E D^p`$. Weighting $`S_t`$ by $`\gamma`$ gives the law of a sum of $`b`$ independent variables, the $`i`$-th having the law of $`S_{t-\mu}`$ weighted by $`\beta_i`$. In particular
```math
 W(t)\mathbb E S_t^\gamma
 =C W(t-\mu)^b\prod_i\mathbb E S_{t-\mu}^{\beta_i}.
 \tag{6}
```
All these moments exist since $`\alpha+\beta_i=\alpha_i>0`$. For equal parameters each $`\beta_i=0`$.

Take $`t=t_0+n\mu`$, $`0\le t_0\le\mu`$, $`N=b^n`$ and put $`T_n=S_t/N`$. Write $`P_n^{[p]}`$ for the law of $`T_n`$ weighted by $`p`$ and $`P_n=P_n^{[0]}`$. For $`n\ge1`$,
```math
 P_n^{[\gamma]}=\mathcal L\left(\frac1b\sum_i Y_i\right),
 \qquad Y_i\sim P_{n-1}^{[\beta_i]}\ \text{independently}.
 \tag{7}
```
All estimates in $`n`$ are uniform over the compact set of $`(\boldsymbol\alpha,t_0)`$.

**Confinement.** There are $`0<l<u<\infty`$ and $`c_2>0`$ such that for every fixed $`j\ge0`$,
```math
 \int_{x\notin[l,u]}(1+x^j)x^p P_n(dx)=O_j(e^{-c_2 N}),
 \qquad p\in\{0,\gamma,\beta_1,\ldots,\beta_b\}.
 \tag{8}
```
Indeed the unnormalized density of $`T_n`$ after dropping a common factor $`N^\alpha`$ is bounded for $`Nx\ge1`$ above and below by
```math
 x^{\alpha-1}\exp\{Nx(-\kappa\log x\pm C_2)\}
```
using $`t_0+n\mu=t_0+\kappa\log N`$ and (1). A fixed interval around a sufficiently small positive $`x_0`$ gives an exponentially large integral, at least $`e^{c_3N}`$ eventually. For $`x<l`$ the upper exponent can be made smaller than $`c_3N/2`$, and for $`x>u`$ below $`-Nx`$. The factors $`x^{\alpha-1+p}`$ are integrable at zero with a uniform margin since $`\alpha+p`$ stays bounded away from zero. The segment $`Nx<1`$ contributes only a polynomial in $`N`$ by the original formula after changing variables to $`s=Nx`$. This proves (8). In particular all fixed positive moments are uniformly bounded, and the means and all power normalizers in (7) are uniformly bounded above and away from zero.

## 4. Variance and higher moments under inverse power weighting

Write $`m_n=\mathbb E T_n`$, $`v_n=\operatorname{Var}(T_n)`$. First,
```math
 m_{n-1}-m_n\ge\frac{\operatorname{Cov}(T_n,T_n^\gamma)}
 {\mathbb E T_n^\gamma}\ge c_4 v_n-O(e^{-c_2 N}).
 \tag{9}
```
Indeed each $`\beta_i\le0`$ implies $`\mathbb E Y_i\le m_{n-1}`$ by the nonpositive covariance with a decreasing power. By (7) the mean of the average exceeds $`m_n`$ by the displayed covariance ratio. For an independent copy $`T'_n`$, twice the covariance is $`\mathbb E[(T_n-T'_n)(T_n^\gamma-(T'_n)^\gamma)]`$. The lower bound follows, since $`x^\gamma`$ has uniformly positive derivative on $`[l,u]`$ and (8) controls the complement. Thus $`m_n`$ decreases and $`v_n\to0`$ pointwise. All higher absolute centered moments tend to zero pointwise by (8), since on $`[l,u]`$ each fixed power of the absolute deviation of order at least two is bounded by a constant times its square. We next prove the uniform bounds
```math
 v_n=O(N^{-1}),\qquad \mathbb E|T_n-m_n|^4=O(N^{-2}).
 \tag{10}
```

Here are details of the moment contraction, including the role of the possibly singular weight at zero. Choose an integer $`k\ge2`$ sufficiently large as specified below. Abbreviate $`m=m_{n-1},\ v=v_{n-1},\ F=\mathbb E|T_{n-1}-m|^{2k}`$ and denote the next values by primes. Write $`e_n`$ for errors bounded in absolute value by a constant times $`e^{-c_5 N}`$ with $`c_5=c_2/b`$ and implicit constants allowed to change at each use.

Take $`D_1,\ldots,D_b`$ independent with common law $`P_{n-1}`$ and write $`Y=\sum_iD_i/b`$. By (7), the law of $`Y`$ under the weight
```math
 w_n(\mathbf D)=
 (\mathbb E T_n^\gamma)\,Y^{-\gamma}
 \prod_i\frac{D_i^{\beta_i}}{\mathbb E T_{n-1}^{\beta_i}}
```
is exactly $`P_n`$. This weight is uniformly bounded and Lipschitz on $`[l,u]^b`$. Extend its restriction to the cube by clamping each argument to $`[l,u]`$, and write $`\widetilde w_n`$ for the extension. For every measurable $`F_0`$ with $`|F_0(y)|\le 1+y^j`$ we have
```math
 \mathbb E F_0(T_n)=\mathbb E[F_0(Y)\widetilde w_n(\mathbf D)]+e_n,
```
uniformly for fixed $`j`$. Indeed, outside the cube the extended weight contributes only $`e_n`$ by (8) at step $`n-1`$. For the original weight the region $`Y<l`$ contributes at most this much by (8) at step $`n`$. On $`Y\ge l`$ the inverse power of the average is bounded, so (8) at step $`n-1`$ for each $`\beta_i`$ and independence control the rest. This handles any singularity at zero.

Now $`Y-m`$ has variance $`v/b`$. Write $`w_*=\widetilde w_n(m,\ldots,m)`$. The difference $`|\widetilde w_n(\mathbf D)-w_*|`$ is bounded by $`C_3\sum_i |D_i-m|`$. Subtracting the constant when integrating $`Y-m`$ gives $`|m'-m|\le C_4 v+|e_n|`$ by Cauchy–Schwarz. Normalization also gives $`|w_*-1|\le C_4\sqrt v+|e_n|`$. Using both estimates in the second moment about $`m`$ and then recentering shows
```math
 |v'-v/b|\le C_6\mathbb E|T_{n-1}-m|^3+|e_n|
 \le \epsilon v+C_{\epsilon,k}F+|e_n|.
 \tag{11}
```
Indeed $`\mathbb E[|Y-m|^2\sum_i|D_i-m|]\le b\mathbb E|T_{n-1}-m|^3`$ by Jensen, and $`v^{3/2}`$ and $`v^2`$ are bounded by a constant times the latter moment. The last inequality follows by splitting at a small fixed absolute value.

For the $`2k`$-th moment of $`Y-m`$ the single-summand contribution is $`b^{1-2k}F`$. Every other nonzero term has $`r\ge2`$ distinct centered factors with exponents $`j_i\ge2`$ totaling $`2k`$. By interpolation between orders 2 and $`2k`$ its expectation in absolute value is bounded by
```math
 v^{k(r-1)/(k-1)} F^{(k-r)/(k-1)}.
```
There are finitely many such terms for fixed $`b,k`$. By Young's inequality they contribute at most $`\epsilon'F+C_{\epsilon',k}v^k`$ for any $`\epsilon'>0`$. Reweight using the common upper bound $`K`$ for $`\widetilde w_n`$ and recenter with $`|x+y|^{2k}\le2|x|^{2k}+C_k|y|^{2k}`$. The mean shift contributes $`O_k(v^k)+e_n`$ since $`v`$ is bounded. Choose $`k`$ so large that $`2K b^{1-2k}< b^{-3k/2}`$ and then $`\epsilon'`$ small. We obtain
```math
 F'\le \theta F+C_k v^k+|e_n|,\qquad \theta=b^{-3k/2}.
 \tag{12}
```

Set $`\xi=b^{-5/6}`$. Choose $`\epsilon`$ in (11) with $`1/b+\epsilon<\xi`$, then $`D`$ large with $`C_{\epsilon,k}+D\theta<D\xi`$. For $`v`$ sufficiently small the two inequalities give
```math
 v'+DF'\le\xi(v+DF)+|e_n|.
```
A small fixed sublevel set of $`v+DF`$ is consequently invariant for all sufficiently late steps. For each parameter pair it is entered strictly at some such step by pointwise convergence. The moments at a fixed step depend continuously on the parameters by (1) and dominated convergence. A finite open cover therefore gives a common starting index by taking the largest entry time among its finitely many neighborhoods.

Iteration first gives $`v_n=O(\xi^n)`$ and then (12) gives $`F_n=O(\xi^{kn})`$ since $`\theta<\xi^k`$. The third absolute centered moment is $`O(\xi^{3n/2})`$ by interpolation. Since $`\xi^{3/2}<1/b`$, (11) with its first bound gives $`v_n=O(b^{-n})`$. Using (12) again gives $`F_n=O(b^{-kn})`$, proving (10) by interpolation.

## 5. A local central limit for the second family

Put $`V_n=N v_n`$ and $`Z_n=\sqrt N(T_n-m_n)`$. By (10), (11) and the mean shift bound,
```math
 |V_n-V_{n-1}|=O(N^{-1/2}),\qquad
 |m_n-m_{n-1}|=O(N^{-1}).
 \tag{13}
```
Thus $`m_n\to m_\infty>0`$ and $`V_n\to V_\infty\ge0`$ uniformly, with errors respectively $`O(N^{-1})`$ and $`O(N^{-1/2})`$.

The density $`h_n`$ of $`Z_n`$ satisfies a useful local convexity bound. At $`s=Nm_n+\sqrt N z`$,
```math
 (\log h_n)''(z)
 =N\left(k''(s)-1/s-(\alpha-1)/s^2\right)\ge -K_1
```
on every fixed bounded $`z`$-interval for sufficiently large $`n`$, since $`s\asymp N`$ there. Hence $`e^{K_1 z^2/2}h_n(z)`$ is convex there. On any smaller compact interval these functions are uniformly bounded by their integral on a larger one divided by a fixed length, using Jensen on symmetric subintervals. Interior secant bounds then give equicontinuity. In particular $`h_n`$ is uniformly bounded near zero, so $`V_n=\mathbb E Z_n^2`$ is uniformly bounded away from zero for large $`n`$.

The laws of $`T_n`$ and the unweighted average $`Y`$ differ in total variation by $`O(N^{-1/2})`$ by the extended-weight estimate, $`|w_*-1|=O(N^{-1/2})`$ and (10). Let $`\chi_n`$ be the characteristic function of $`Z_n`$. Replacing $`T_n`$ by $`Y`$ in this characteristic function and using (13) gives
```math
 \chi_n(y)=\chi_{n-1}(y/\sqrt b)^b+O((1+|y|)N^{-1/2}).
```
Iterate a fixed $`r`$ steps. For fixed $`y`$ the error tends uniformly to zero as $`n\to\infty`$. The remaining expression is $`\chi_{n-r}(y/b^{r/2})^{b^r}`$. By the bounded third absolute moments of $`Z_j`$, its difference from $`e^{-V_{n-r}y^2/2}`$ is $`O_y(b^{-r/2})`$ for large $`r`$. Letting $`r\to\infty`$ gives convergence to the Gaussian characteristic function of variance $`V_\infty`$.

Consequently, with $`\varphi_v`$ the normal density of mean zero and variance $`v`$,
```math
 h_n(z)=\varphi_{V_\infty}(z)+o(1)
 \tag{14}
```
uniformly on compact $`z`$-sets and in the parameters. Indeed, along any parameter sequence take a subsequence with convergent $`V_\infty`$. The characteristic functions give weak convergence to that Gaussian and the local compactness of the densities identifies every local uniform subsequential limit.

## 6. Matching the two transforms

Let
```math
 L_\infty(t)=\lim_{n\to\infty} b^{-n} L(t+n\mu).
```
For $`0\le t\le\mu`$ convergence follows by (6) since $`\log\mathbb E S_{t+n\mu}^p=p n\log b+O(1)`$ for each power in (8). The resulting series converges uniformly. Its first and second derivatives exist by the uniform convergence of the corresponding derivatives of the approximants, which are $`m_n`$ and $`V_n`$. Equivalently the same proof works on any bounded range of base points $`t`$. We have
```math
 L_\infty(t+\mu)=bL_\infty(t),\quad
 R(t)=L_\infty'(t)>0,\quad V(t)=L_\infty''(t)>0.
```
Both derivatives scale by the same factor $`b`$. Thus $`R`$ increases from zero to infinity. At large $`t`$, writing $`t=t_0+n\mu`$ as before, (13) yields
```math
 \mathbb E S_t=R(t)+O(1),\qquad
 \operatorname{Var}S_t=V(t)+O(\sqrt{R(t)}),\qquad V(t)\asymp R(t).
```
The bounds (8) and (10) give $`\log\mathbb E S_t^p=p\log R(t)+o(1)`$ for every power in (8). Put $`B=\sum_i\beta_i=A_0-b\alpha`$. Telescoping (6) forward and using $`R(t+j\mu)=b^j R(t)`$ now gives
```math
 \begin{aligned}
 L(t)-L_\infty(t)
 &=\sum_{j\ge1}b^{-j}\left[\log\mathbb E S_{t+j\mu}^\gamma
 -\sum_i\log\mathbb E S_{t+(j-1)\mu}^{\beta_i}-\log C\right]\\
 &=\sum_{j\ge1}b^{-j}\left[(\gamma-B)\log R(t)
 +\big(j(\gamma-B)+B\big)\log b-\log C\right]+o(1)\\
 &=\alpha\log R(t)+\frac{A_0}{b-1}\log b-\frac{\log C}{b-1}+o(1).
 \end{aligned}
 \tag{15}
```

Take $`s=R(t)`$ and put
```math
 \Lambda(s)=s\log s-ts+L_\infty(t),\qquad
 x=\Lambda'(s)=\log s+1-t,\qquad v=s\Lambda''(s)=1-s/V(t).
```
At $`s+h\sqrt s`$ for bounded $`h`$, the left side of the identity
```math
 \log\operatorname{density}_{S_t}(z)
 = t z-L(t)+(\alpha-1)\log z-z\log z+k(z)
```
is $`-\frac12\log(2\pi V(t))-h^2s/(2V(t))+o(1)`$ by (14) and the bounded difference between $`s`$ and the true mean. Evaluating first at $`h=0`$ and using (15), then subtracting that value from the general formula, gives
```math
 \begin{aligned}
 e^{k(s)}&=
 b^{A_0/(b-1)} C^{-1/(b-1)}
 \frac{s}{\sqrt{2\pi V(t)}} e^{\Lambda(s)}(1+o(1)),\\
 k(s+h\sqrt s)-k(s)-x h\sqrt s&=v h^2/2+o(1).
 \end{aligned}
 \tag{16}
```
All these remainders are uniform for $`h`$ in compact sets. In the second line, convexity of $`k`$ and comparison at opposite increments show that any subsequential limit of $`v`$ is nonnegative.

Under the tilt of $`Z`$ at $`s`$, the second line of (16) is the log moment generating function of $`\sqrt s(Z-x)`$. Along any sequence with $`v`$ converging, it gives convergence in law and moments to the corresponding centered Gaussian, initially allowing variance zero. Indeed, bounds at both signs of any larger fixed argument give tightness and uniform integrability for all the smaller exponential weights and powers, and the limiting transform determines the law. Consequently $`s k''(s)=v+o(1)`$. By (4) this bounds $`v`$ away from zero, and $`V(t)\asymp s`$ bounds it away from one. The bounds hold for all $`s>0`$ by $`v(bs)=v(s)`$.

## 7. Inverting the original tilt

Since $`\Lambda''(s)=v/s>0`$ and $`\Lambda'(bs)=\Lambda'(s)+a`$, the variable $`x=\Lambda'(s)`$ runs through the line. Define $`I(x)=sx-\Lambda(s)`$. Then $`I'=s`$, $`I''=s/v`$ and $`I(x+a)=b I(x)`$ by scaling. Indeed $`\Lambda(bs)=b\Lambda(s)+bas`$, and $`(b-1)I(x)=I(x+a)-I(x)>0`$. The limit $`x\to\infty`$ corresponds uniformly to $`s\to\infty`$ since $`a`$ stays in a compact positive interval and the base-point quantities are uniformly bounded.

Let $`p_s`$ be the density of $`\sqrt s(Z-x)`$ under tilt $`s`$. By (3) the characteristic functions are dominated by a common function integrable against every polynomial. Fourier inversion and (16) give $`p_s^{(j)}=\varphi_v^{(j)}+o(1)`$ uniformly on the line at each fixed order, again taking subsequences of $`v`$ if necessary. In particular
```math
 g(x)=e^{k(s)-sx}\sqrt s\,p_s(0),\qquad
 (\log g)''(x)=s(\log p_s)''(0)\sim-s/v .
```
The first line of (16) and $`s/V(t)=1-v`$ give the density equivalent stated at the start. Holding the tilt fixed while differentiating gives the derivative equivalents by the product rule, since every derivative falling on the rescaled $`p_s`$ costs only a factor $`\sqrt s`$ instead of $`s`$. Finally
```math
 \frac{s\Pr(Z>x)}{g(x)}
 =\int_0^\infty e^{-y}\frac{p_s(y/\sqrt s)}{p_s(0)}\,dy
 \longrightarrow 1
```
by the uniform boundedness of the densities and the positive lower bound at zero. This completes the argument.
