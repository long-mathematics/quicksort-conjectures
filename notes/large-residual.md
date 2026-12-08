# The residual dominates at a local heat contact for large beta parameters

**Research note · 8 December 2026.** Proposed proof awaiting independent review. The [variance decomposition](split-response.md) cannot give an inequality valid for all parameters at all local quadratic heat contacts. In fixed entropy units the ratio of the opposing residual to the positive variance term grows linearly with the parameter at one such contact. The argument leaves open whether this is the globally last contact and what happens below the known threshold.

Let $`Y_a=\mu_a X_a`$ be the centered binary split-tree limit, $`U\sim\operatorname{Beta}(a,a)`$, $`V=1-U`$, $`H=-U\log U-V\log V`$ and $`\mu_a=\mathbb E H`$. Set
```math
 W_a=4a Y_a,\qquad R=(2U-1)^2,\quad
 D(R)=\log 2-H,\quad G=4aD(R),\quad T=G-\mathbb E G.
```
Thus $`W_a\stackrel d=T+U W_a^{(1)}+V W_a^{(2)}`$ with the usual independent copies. Write $`S_a`$ for the least Gaussian variance making the law of $`W_a`$ log-concave, which exists by the [Gaussian criterion](gaussian-criterion.md). Log-concavity is preserved when the Gaussian variance is increased.

**Claims.** Tilt $`W_a`$ by $`\exp(W_a/2)`$ and divide by $`\sqrt a`$. The resulting variable $`B_a`$ converges as $`a\to\infty`$ in law and with all real exponential moments to
```math
 B(dx)=C x^{-1/2}e^{-x^2/12}\mathbf1_{x>0}\,dx.
```
There is an explicit constant $`c_*>0`$ such that
```math
 \liminf_{a\to\infty} S_a/a\ \ge\ c_*.
```
In the smoothed density of $`W_a`$ there is a local zero-curvature contact at variance $`s_a`$ and position $`x_a`$ with
```math
 s_a/a\to c_*,\qquad (x_a-s_a/2)/\sqrt a\to y_* .
```
In the units of $`Y_a`$ the local contact variance has derivative asymptotic to $`-c_*/(16a^2)`$. The ratio in the last display of this note is asymptotic to $`c_* a/8`$.

## 1. The critical tilt

Write $`M_a(t)=\mathbb E e^{t W_a}`$. We have
```math
 R\sim\operatorname{Beta}(1/2,a),\qquad
 D(r)=\sum_{j\ge1}\frac{r^j}{2j(2j-1)}
 \le -\tfrac12\log(1-r)-r^2/6,\qquad D(r)\le r\log2 .
```
The first inequality follows by comparing power series, retaining the difference at order two. In particular for $`0<r_0<1/2`$
```math
 \mathbb E e^{r_0 G}\le
 \frac{\mathrm B(1/2,(1-2r_0)a)}{\mathrm B(1/2,a)}=O_{r_0}(1)
 \qquad(a\ge1).
```
Also $`\mathbb E G\to1`$ from $`D(r)=r/2+O(r^2)`$ and the first two beta moments.

For every fixed $`r_0<1/2`$ with $`r_0>0`$ there is a constant $`A`$ such that $`M_a(t)\le e^{At^2}`$ for $`|t|\le r_0`$ and all sufficiently large $`a`$. Indeed choose $`A`$ to give
```math
 \mathbb E e^{tT-2At^2 UV}\le1 .
```
Near zero the quadratic coefficient is $`\operatorname{Var}(T)/2-2A\mathbb E UV`$, uniformly negative for large enough $`A`$. The Taylor remainder is uniform for fixed $`A`$ by the preceding exponential moment estimate at a slightly larger argument. On the remaining compact set away from zero, use $`UV\to1/4`$ in probability and uniform integrability of $`e^{r_0|T|}`$ to get the inequality for sufficiently large $`A,a`$. Increasing $`A`$ preserves the near-zero inequality. Iteration from zero followed by passage to the centered fixed point proves the bound. Consequently on any smaller interval the transforms are uniformly Lipschitz, and $`M_a(1/4)\ge1`$.

For each fixed $`\Lambda>0`$ put $`b_a=1/2+\Lambda/\sqrt a`$. Uniformly in $`0\le t\le b_a`$, the unnormalized tilted beta integrand satisfies
```math
 (1-r)^{a-1} e^{4atD(r)}
 \le 4\exp\left(-\tfrac{a-1}{3}r^2+4\Lambda(\log 2)\sqrt a\,r\right).
```
This uses $`2(a-1)D(r)`$ to cancel the singular power, keeping the extra $`2D(r)\le2\log2`$. Since $`\mathrm B(1/2,a)\sim\sqrt{\pi/a}`$, integration with the remaining factor $`r^{-1/2}/\mathrm B(1/2,a)`$ gives $`O_\Lambda(a^{1/4})`$ overall and $`O_\Lambda(e^{-ca})`$ on $`r>1/4`$ for some $`c>0`$.

On $`R\le1/4`$ both child frequencies are at most $`3b_a/4<0.4`$ for large $`a`$. On the complement one frequency is at most $`b_a/2`$ and the larger is at most $`b_a`$. Therefore
```math
 M_a(b_a)\le C_\Lambda a^{1/4}+ C_\Lambda e^{-ca} M_a(b_a)
```
by the split equation and monotonicity of $`M_a`$ on the nonnegative axis. Finiteness at each fixed parameter follows from the [split-tree moment generating function bound](split-shape.md#exponential-moments), or the same estimate can first be used on finite-depth iterates with their preceding iterate on the right. We conclude $`M_a(b_a)=O_\Lambda(a^{1/4})`$ and the complementary region contributes negligibly also to the full split transform.

Now take $`t=1/2+\lambda/\sqrt a`$ with fixed real $`\lambda`$. Substitute $`z=\sqrt a\,r`$ on the central region. The exponent satisfies
```math
 (a-1)\log(1-r)+4atD(r)-t\mathbb E G
 \ \longrightarrow\ -z^2/3+2\lambda z-1/2 .
```
For bounded $`z`$ both child frequencies tend to $`1/4`$, so the product of child transforms divided by $`M_a(1/4)^2`$ tends to one by the uniform Lipschitz bound. The Gaussian majorant above justifies dominated convergence. Thus
```math
 \frac{M_a(1/2+\lambda/\sqrt a)}{a^{1/4}M_a(1/4)^2}
 \ \longrightarrow\
 \frac{e^{-1/2}}{\sqrt\pi}
 \int_0^\infty z^{-1/2}\exp(-z^2/3+2\lambda z)\,dz.
```
The same limit holds at purely imaginary $`\lambda`$ by the identical majorant and the subcritical bounds on the child transforms, using absolute values and bounded first exponential moments. Divide by the value at $`\lambda=0`$ and put $`x=2z`$. This proves convergence of the moment generating functions of $`B_a`$ on the whole real axis, hence the asserted law and moment convergence.

## 2. The limiting smoothing variance is exactly computable

For $`s>0`$ and observation $`y`$ the law $`B`$ under Gaussian weight $`\exp(-(x-y)^2/(2s))`$ is that of $`\sqrt\nu\,Z_\eta`$, where
```math
 \nu=\frac{6s}{6+s},\quad \eta=\frac{y\sqrt\nu}{s},\qquad
 \Pr(Z_\eta\in dz)=C_\eta z^{-1/2}\exp(-z^2/2+\eta z)\mathbf1_{z>0}\,dz.
```
Write $`m=m(\eta)`$ and $`v=v(\eta)`$ for the mean and variance of $`Z_\eta`$. Differentiating in the natural exponential family and integrating the derivative of $`z^{1/2}e^{-z^2/2+\eta z}`$ give
```math
 m'=v=\tfrac12+\eta m-m^2,\qquad
 v'=m+(\eta-2m)v,\qquad
 v''=2v(1-v)+(\eta-2m)v'.
```
We have $`v\to0`$ at $`-\infty`$ by the substitution $`w=|\eta|z`$ and gamma convergence with moments. At $`+\infty`$ the law of $`Z_\eta-\eta`$ tends in moments to a standard normal. Indeed on $`z\ge\eta/2`$ the factor $`(z/\eta)^{-1/2}`$ multiplying the centered Gaussian is bounded and converges pointwise to one in centered coordinates, while $`0<z<\eta/2`$ gives an exponentially small contribution even with any fixed polynomial weight. Hence $`v\to1`$ at $`+\infty`$.

If $`h_s`$ is the density of $`B`$ smoothed by a Gaussian of variance $`s`$, then
```math
 (\log h_s)''(y)=\frac{\nu v(\eta)-s}{s^2}.
```
Indeed differentiating the Gaussian integral gives the posterior variance minus $`s`$ divided by $`s^2`$. Thus log-concavity is equivalent to $`\sup_\eta v(\eta)\le1+s/6`$. The supremum must exceed one, since otherwise every positive Gaussian smoothing would be log-concave, contradicting the pointwise limit at positive positions where the original log density has second derivative $`1/(2x^2)-1/6>0`$.

Whenever $`v=1`$ we have $`v'=\eta-m=1/(2m)>0`$. Thus there is a single upward crossing of one. In the region $`v>1`$ every critical point is a strict nondegenerate maximum by the formula for $`v''`$. Since the limits at both ends are below the supremum, there is exactly one such maximum, at $`\eta_*`$. Set
```math
 v_*=v(\eta_*),\qquad c_*=6(v_*-1),\qquad
 y_*=\eta_*\sqrt{c_* v_*}.
```
These define the exact last smoothing variance and its unique contact position for $`B`$. The contact is nondegenerate. For $`F(s,y)=(\log h_s)''(y)`$ we have $`F=F_y=0`$, $`F_{yy}<0`$ and $`F_s=F_{yy}/2<0`$ there by the heat equation for $`h_s`$.

## 3. Scaling back to the finite-parameter laws

If $`N_s`$ is an independent centered Gaussian of variance $`s`$, tilting $`W_a+N_s`$ by parameter $`1/2`$, subtracting $`s/2`$ and dividing by $`\sqrt a`$ gives exactly the law of $`B_a+N_{s/a}`$. These changes preserve log-concavity in both directions. For any fixed $`0<c<c_*`$, the limiting law $`B+N_c`$ fails log-concavity with strictly positive curvature somewhere. The smoothed densities for $`B_a+N_c`$ and their derivatives converge locally uniformly to the corresponding limiting ones by bounded continuous Gaussian kernels and their derivatives. This proves $`S_a/a\ge c`$ for all sufficiently large $`a`$, and hence the lower bound claimed above.

The same convergence holds jointly with any fixed number of derivatives in the variance and position on compact subsets of $`(0,\infty)\times\mathbb R`$. In particular, near $`(c_*,y_*)`$ the equations $`F=F_y=0`$ for the smoothed log curvature of $`B_a`$ have a unique nearby solution for all sufficiently large $`a`$, converging to this pair. To see stability directly, subtract the two equations multiplied by the inverse of their limiting Jacobian at the contact from the vector of input coordinates. On a sufficiently small closed ball this map has Lipschitz constant below $`1/2`$ for all large $`a`$ and moves the center by $`o(1)`$. It maps the ball to itself and has a unique fixed point. The signs of $`F_{yy},F_s`$ persist. Undoing the tilt and scale proves the local contact assertion.

The argument does not exclude additional contacts for which $`|(x-s/2)/\sqrt a|`$ is unbounded. Ruling out such contacts would be necessary to deduce a matching global upper bound from this approach.

## 4. Differentiating the local branch

We now show that the local contact variance in the **fixed entropy units** $`Y_a`$ has negative derivative for all sufficiently large $`a`$. The preceding convergence of contact positions alone would only give negative derivatives along a sequence. Put $`\dot F=a\partial_a F`$ at fixed transform argument and write
```math
 N_a(\lambda)=\frac{M_a(1/2+\lambda/\sqrt a)}{M_a(1/2)}.
```
This is the moment generating function of $`B_a`$. We prove
```math
 \dot N_a(it)\longrightarrow0\quad(t\in\mathbb R),\qquad
 |\dot N_a(it)|\le C(1+t^2).
 \tag{1}
```
Here $`\dot N_a`$ differentiates the entire quotient, including the dependence of the argument of $`M_a`$ on $`a`$.

### Bounds on the differentiated transform

At each fixed positive $`a`$, $`M_a(z)`$ is jointly holomorphic locally in $`a,z`$ for bounded complex $`z`$. One justification uses the normal-family argument of the [parameter estimate](parameter-count.md#complexification-of-the-split-parameter). On a sufficiently small complex neighborhood of a positive parameter, the phase toll $`4a(\mu_a-H)`$ is bounded, centered under the complex beta weight, and the integral of $`U^2+V^2`$ under its total variation is below one. Hence finite split iterates from 1 satisfy $`|M^{[n]}(z)-1|\le C|z|^2`$ on a common small disk $`|z|\le h`$ by the same Taylor and product induction. To cover $`|z|\le D_0`$ increase $`K`$ in the bound $`|M^{[n]}(z)|\le e^{K|z|^2}`$ until
```math
 e^{D_0\sup|T|}\int e^{-2K h^2 UV}\, |dP_a|<1 .
```
This is possible locally uniformly by a common integrable beta envelope and gives the induction outside the small disk. For real parameters mean-square convergence of the iterates and the bounds at twice the real argument give transform convergence. Local boundedness and uniqueness on real arguments give the holomorphic limit.

Put $`A_a=\mathbb E G`$ and $`J_a=a(\log(1-R)-\mathbb E\log(1-R))`$. The following limits will be used,
```math
 A_a\to1,\qquad \dot A_a\to0,\qquad
 -a\mathbb E\log(1-R)\to\tfrac12.
```
Indeed $`aR`$ converges to $`Q`$ with density $`x^{-1/2}e^{-x}/\sqrt\pi`$ on the positive line by its beta density. All moments converge, and the same holds jointly with $`-a\log(1-R)`$ and $`G`$ tending to $`Q`$ and $`2Q`$ respectively. For justification, $`-a\log(1-R)`$ has a bounded exponential moment at every fixed rate in $`(0,1)`$ by the beta ratio from Section 1, and $`G\le -2a\log(1-R)`$. The derivative identity $`\dot A_a=A_a+\mathbb E[GJ_a]`$ gives $`1-2\operatorname{Var} Q=0`$ in the limit. Differentiating the split integral at fixed $`z`$ gives
```math
 \begin{aligned}
 \dot M_a(z)&=P_a(z)+\mathbb E e^{zT}
   (\dot M_a(zU)M_a(zV)+M_a(zU)\dot M_a(zV)),\\
 P_a(z)&=\mathbb E e^{zT} M_a(zU)M_a(zV)
   [J_a+z(G-\dot A_a)] .
 \end{aligned}
 \tag{2}
```
Here $`P_a(z)`$ denotes a source term, with the notation $`dP_a`$ reserved for the split measure.

For $`p=\Re z`$ in $`[0,1/2]`$ define the probability measure on splits with density $`e^{pT}M_a(pU)M_a(pV)/M_a(p)`$ relative to the original law. Its expectation of $`U^2+V^2`$ is at most $`3/4`$ for all sufficiently large $`a`$, uniformly in $`p`$. Indeed the probability of $`R>1/4`$ is exponentially small by the central and complementary bounds in Section 1, and otherwise $`U^2+V^2\le5/8`$. The exponentially small estimate on the complementary part survives multiplication by any fixed power of $`a`$ or $`|\log(1-R)|`$. To see this in the beta integral, use $`a-2`$ in place of $`a-1`$ in the quadratic exponent estimate of Section 1, retaining a factor $`1-R`$ to absorb the logarithms.

We claim the following bounds, for sufficiently large $`a`$,
```math
 \begin{aligned}
 |\dot M_a(z)|&\le Ca |z|^2 M_a(p) &&(0\le p\le1/2),\\
 |\dot M_a(z)|&\le C |z|^2 M_a(p) &&(0\le p\le 0.4).
 \end{aligned}
 \tag{3}
```
They hold first for the source $`P_a`$. On a fixed small disk this follows uniformly by Cauchy's estimate, the subcritical bounds in Section 1, the exponential moment of $`-a\log(1-R)`$, and the vanishing of the value and first derivative of $`P_a`$ by centering. Outside this disk use the probability measure just defined. Its expectation of $`|J_a|+G`$ is $`O(a)`$ by the complementary estimate and the trivial bound on $`R\le1/4`$. When $`p\le0.4`$ this expectation is $`O(1)`$, since $`pG\le-0.8a\log(1-R)`$ and both child transforms are bounded. Thus the absolute value of the source divided by $`M_a(p)`$ is bounded by $`C a (1+|z|)`$ or $`C(1+|z|)`$, respectively, which suffices off the disk. For (3) divide (2) by $`|z|^2 M_a(p)`$ and take suprema on each of the indicated strips intersected with an arbitrary frequency disk. For fixed $`a`$ these suprema are finite by local holomorphy and centering. The multiplier of the supremum is at most $`3/4`$ by the split expectation above. Absorption proves (3).

In fact $`\dot M_a(z)\to0`$ uniformly on compact subsets of $`0\le\Re z\le0.4`$. To see this first consider $`P_a(z)`$. The child transforms can be replaced by $`M_a(z/2)^2`$ with an error tending uniformly to zero on such compact sets by the uniform subcritical derivative bounds in frequency and $`U,V\to1/2`$. The remaining factor converges to
```math
 \mathbb E e^{z(2Q-1)}[\tfrac12-Q+2zQ]=0
```
by the gamma integral. Uniform integrability and equicontinuity follow from the same exponential bounds with a slightly larger subcritical exponent. This convergence holds also on a small complex disk around zero, so $`P_a(z)/z^2\to0`$ there on a smaller disk by the maximum principle. Now absorb the multiplier on compact frequency disks as before.

### Cancellation at the critical tilt

Take $`z=1/2+it/\sqrt a`$ for real $`t`$. Divide (2) by $`M_a(1/2)`$. On $`R\le1/4`$ the child derivatives are evaluated at real parts at most $`3/8`$ and hence give $`o(1)`$ for fixed $`t`$ and $`O(1+t^2)`$ for all $`t`$, using (3). On the complement even the $`O(a)`$ factor in (3) is absorbed by the exponential estimate. For the source, use the scaling $`x=\sqrt a R`$ in Section 1. The bracket
```math
 J_a+z(G-\dot A_a)\longrightarrow
 \tfrac12-x^2/3+2itx
```
at each fixed $`x`$, since $`\log(1-R)+2D(R)=-R^2/3+O(R^3)`$. On the central region it is bounded by $`C(1+x^2+|t|x)`$. The Gaussian majorant and the complementary estimate thus give
```math
 \frac{\dot M_a(1/2+it/\sqrt a)}{M_a(1/2)}
 \longrightarrow
 \mathbb E\left[e^{2itX}(\tfrac12-X^2/3+2itX)\right],
```
where $`X`$ has density proportional to $`x^{-1/2}e^{-x^2/3}`$ on $`x>0`$. The quotients are bounded by $`C(1+t^2)`$.

Differentiating the moving argument adds $`-it\,\mathbb E[B_a e^{it B_a}]/2`$ after division by the denominator. Its limit is $`-it\mathbb E[X e^{2itX}]`$ by the moment convergence of Section 1. Integrating the derivative of $`x^{1/2}e^{-x^2/3+2itx}`$ shows
```math
 \mathbb E[e^{2itX}(\tfrac12-X^2/3+itX)]
 =\tfrac14\mathbb E e^{2itX}.
```
The denominator derivative contributes exactly the opposite in the limit, using the same formula at $`t=0`$. This proves (1).

### Consequence for the variance decomposition

Write $`c(a)=s_a/a`$ and $`y(a)=(x_a-s_a/2)/\sqrt a`$ for the contact in Section 3, so $`c(a)\to c_*>0`$ and $`y(a)\to y_*`$. Gaussian convolution and (1) imply that at fixed positive smoothing variance and fixed position the logarithmic parameter derivatives $`a\partial_a`$ of the density of the smoothed $`B_a`$ and each fixed spatial derivative converge locally uniformly to zero. Indeed the Fourier integral has the integrable majorant $`C(1+t^2)|t|^j e^{-\delta t^2/2}`$ for variance bounded below by $`\delta>0`$. The limiting density is positive. The two equations for the smoothed log curvature and its first spatial derivative have uniformly invertible Jacobian near the limiting contact by Section 3. Thus the local branch is continuously differentiable for large $`a`$, and implicit differentiation gives $`a c'(a)\to0`$ and $`a y'(a)\to0`$.

In the units of $`Y_a`$, the variance at this local contact is
```math
 \sigma(a)=\frac{c(a)}{16a},\qquad
 \sigma'(a)\sim-\frac{c_*}{16a^2}.
```
The [variance formula](mass-response.md#the-variance-is-strictly-completely-monotone) gives $`V'(a)\sim-1/(2a^3)`$ for $`V(a)=\operatorname{Var}(Y_a)`$. Indeed for $`g(t)=(1+t)\psi_1(1+t)`$ its integral formula gives $`t^3g''(t)\to1`$ by rescaling, as the bounded kernel $`(s/(1-e^{-s}))'`$ tends to $`1/2`$ at zero. Now $`V'(a)=-\int_1^2 u g''(au)\,du`$.

Let $`L`$ denote the log curvature of $`Y_a`$ smoothed at variance $`\sigma`$, evaluated at the corresponding local contact, and let $`\mathcal R`$ be the [residual after removing the variance contribution](split-response.md). Along the contact $`L=L_y=0`$, $`L_{yy}<0`$ and $`L_\sigma=L_{yy}/2`$. Differentiating the zero-curvature equation gives
```math
 \boxed{\qquad
 \frac{-\mathcal R}{V'(a)L_{yy}/2}
 =1+\frac{\sigma'(a)}{V'(a)}
 \sim \frac{c_*}{8}\,a .
 \qquad}
```
Thus at a quadratic heat contact of the actual beta family the residual can overpower the variance term by an arbitrarily large factor. These contacts occur above the conjectured threshold. We have not proved that the corresponding variances are the last variances for global log-concavity. The restricted assertion about last contacts below the threshold remains open.
