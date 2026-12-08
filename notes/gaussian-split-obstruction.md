# Why conditional log-concavity does not settle the Gaussian test

**Research note · 8 December 2026.** At the last Gaussian smoothing variance in the [Gaussian criterion](gaussian-criterion.md), one might try to deduce strictly negative curvature from the log-concavity of two independent smoothed children. The split mixture can lose strict curvature even when the child and output agree on any prescribed finite list of moments. The example below leaves open what the full fixed-point identity implies.

## The obstruction

Let $`U\sim\operatorname{Beta}(a,a)`$, $`V=1-U`$, $`H(u)=-u\log u-(1-u)\log(1-u)`$, $`\mu=\mathbb E H(U)`$ and $`b(u)=\mu-H(u)`$. For a law $`F`$ write
```math
 TF=\mathcal L\big(b(U)+UX_1+VX_2\big),\qquad X_1,X_2\sim F
```
with independent children independent of the split. The centered fixed law has density $`f`$ and is the law of $`Y_a=\mu X_a`$ in the [entropy normalization](beta-zero.md). Write $`\varphi_s`$ for the centered Gaussian density of variance $`s`$.

**Theorem.** Fix any $`a>0`$, integer $`K\ge2`$ and $`S>0`$. There is a compactly supported law $`F`$ matching the first $`K`$ moments of the centered fixed law, and a variance $`s_*>S`$, such that the following hold.

1. The child density $`h=F*\varphi_{s_*}`$ has strictly negative log curvature everywhere.
2. The output density $`g=(TF)*\varphi_{s_*}`$ is log-concave and has a point $`y_*`$ of zero log curvature. The variance $`s_*`$ is the smallest positive smoothing variance giving log-concavity of the output.
3. The moments of $`h`$ and $`g`$ agree through order $`K`$. For every $`0<u<1`$ the conditional output density $`g_u`$ given $`U=u`$ has strictly negative log curvature everywhere.

In particular the conditional score variance can exactly cancel the conditional curvature. With the posterior split measure $`\pi_y(du)=g_u(y)P_a(du)/g(y)`$, where $`P_a`$ is the beta law, differentiation gives
```math
 (\log g)''(y)
 =\mathbb E_{\pi_y}[(\log g_U)''(y)]
 +\operatorname{Var}_{\pi_y}((\log g_U)'(y)).
```
At $`y_*`$ the two terms sum to zero. The same example has $`(\log g)'''(y_*)=0`$ and $`(\log g)^{(4)}(y_*)\le0`$, since the second derivative attains its maximum there.

## Proof

**Choose a reference smoothing variance.** The true density $`f`$ is positive and smooth with all real exponential moments. Its log curvature is strictly negative outside a compact interval by the [left](beta-left-curvature.md) and [right](beta-right-curvature.md) tail results. By [Theorem 2 of the Gaussian criterion](gaussian-criterion.md), choose a fixed $`s_0>S`$ so that $`f*\varphi_{s_0}`$ has strictly negative log curvature everywhere. Write $`r=(\log f)'`$. The tail signs and exponential moments imply that $`r`$ decreases to $`-\infty`$ on the right and tends to $`+\infty`$ on the left.

**Change the child in the far right tail.** For large $`R`$ replace $`f`$ beyond $`R`$ by its exponential tangent
```math
 f(R)e^{-\lambda(x-R)},\qquad \lambda=-r(R)>0.
```
Optionally truncate the resulting function to $`[-L,L]`$ with $`L\ge R`$. Use $`L=\infty`$ for the untruncated case. Correct the moments of orders $`0,\ldots,K`$ by adding a linear combination of $`K+1`$ fixed smooth bumps on a fixed bounded open interval. Their moment matrix can be chosen invertible by concentrating bumps of integral one at distinct points, giving a matrix arbitrarily close to a Vandermonde matrix.

These corrections tend to zero in every fixed derivative norm as $`R\to\infty`$, uniformly in $`L\ge R`$. Indeed the original tail moments tend to zero and the replacement has absolute moments of each fixed order $`j`$ bounded by $`C_j f(R)(1+R^j)`$ since $`\lambda\ge1`$ eventually. These bounds tend to zero by the tail slope. Positivity on the bump supports persists. Denote the resulting probability law by $`F_{R,L}`$. Its density is positive and continuously differentiable in the interior of its support. The laws converge in total variation to the true law uniformly in $`L\ge R`$.

**The smoothed child stays strictly log-concave.** We show this at $`s_0`$ for all sufficiently large $`R`$ and finite $`L\ge R`$. Write $`p`$ for the child density on $`(-L,L)`$ and $`r_p=p'/p`$. There is a fixed $`D`$ such that for $`D\le |m|<L`$,
```math
 (z-m)(r_p(z)-r_p(m))\le0\qquad(-L<z<L).
```
Indeed the scores are uniformly bounded on the fixed central interval containing the bumps and all possible failures of the original tail monotonicity. Outside it the scores decrease, allowing a constant continuation at $`R`$. Choose $`D`$ beyond the central interval where the original scores on both sides already bound all the central scores, then take $`R>D`$.

Let $`Z`$ have the posterior density proportional to $`p(z)w_y(z)`$, $`w_y(z)=e^{-(z-y)^2/(2s_0)}`$, and let $`m`$ and $`V_y`$ be its mean and variance. Integration by parts gives
```math
 \frac{V_y}{s_0}-1
 =\operatorname{Cov}(Z,r_p(Z))
 -\frac{[(z-m)p(z)w_y(z)]_{-L}^{L}}{\int_{-L}^L p(z)w_y(z)\,dz},
```
where endpoint values are interior limits. The boundary term being subtracted is strictly positive. Thus $`V_y<s_0`$ whenever $`|m|\ge D`$. The posterior mean increases in $`y`$, with derivative $`V_y/s_0`$. The means for the true law range over the entire line. Choose two fixed positions where they strictly bracket $`[-D,D]`$. This bracketing persists by total variation convergence. Between these positions the smoothed densities and their first two derivatives converge uniformly to those of $`f*\varphi_{s_0}`$, since the Gaussian and its derivatives are bounded. Strict negativity persists on this compact interval as well. This proves the claim by the conditional-variance identity.

**The output fails at the same variance.** Fix such a large $`R`$ and first use $`F_{R,\infty}`$. Its density $`p`$ equals $`C e^{-\lambda x}`$ eventually and is bounded by $`C' e^{-\lambda x}`$ everywhere. We claim that the density $`q`$ of the output smoothed at $`s_0`$ satisfies
```math
 q(x)\sim
 \frac{2C\Gamma(a)}{B(a,a)\lambda^a}
 e^{\lambda\mu+s_0\lambda^2/2}\,x^{-a} e^{-\lambda x}
 \qquad(x\to+\infty).
```

By symmetry integrate over $`0<u\le1/2`$ and double. Write $`v=1-u`$. For $`0<u<1/3`$ the conditional density is
```math
 q_u(x)=\frac1v\mathbb E\,p\left(\frac{x-b(u)-uX-G}{v}\right),
```
where $`X\sim F_{R,\infty}`$ and $`G\sim N(0,s_0)`$ are independent. The exponential upper bound gives $`e^{\lambda x}q_u(x)\le C''e^{-\lambda ux}`$ for $`x>0`$, using $`u/v\le1/2`$. At $`u=t/x`$ for fixed $`t>0`$, dominated convergence gives the limit $`C e^{-\lambda t+\lambda\mu+s_0\lambda^2/2}`$ for this rescaled density. One can dominate the random integrand by a constant times $`e^{\lambda |G|\,3/2+\lambda X_+/2}`$. Changing variables to $`t`$ in the beta integral now gives the claimed equivalent by integrating $`t^{a-1}e^{-\lambda t}`$. For $`1/3\le u\le1/2`$, choose $`\lambda<\tau<3\lambda/2`$ and bound the Gaussian density by a constant times $`e^{-\tau x}`$. Both child transforms at $`\tau u,\tau v`$ are uniformly bounded, giving $`q_u(x)=O(e^{-\tau x})`$.

Consequently
```math
 \frac{q(2x)^2}{q(x)q(3x)}\longrightarrow (3/4)^a<1 .
```
Choose a finite $`x`$ witnessing the strict violation. As $`L\to\infty`$ at fixed $`R`$, the moment corrections converge to those for $`L=\infty`$ and the child laws converge in total variation. The three smoothed output values converge too. Thus a sufficiently large finite $`L`$ preserves this violation. Fix $`F=F_{R,L}`$.

**Take the last contact.** The unsmoothed output $`TF`$ is compactly supported. Its Gaussian posterior variance is bounded by a constant independently of the center and smoothing variance. Hence for large enough variance the smoothed output has strictly negative log curvature everywhere. On any compact interval of positive variances the posterior concentrates at the right or left support endpoint as the center tends to the corresponding infinity, uniformly in the variance. Indeed the factor $`e^{-z^2/(2s)}`$ is bounded above and away from zero on the support, while $`e^{yz/s}`$ favors every fixed neighborhood of the extreme point over the complement of a slightly larger neighborhood.

It follows by continuity that there is a largest $`s_*\ge s_0`$ at which the posterior variance is at least $`s_*`$ somewhere. The strict failure at $`s_0`$ implies $`s_*>s_0`$. At $`s_*`$ the posterior variance is at most $`s_*`$ everywhere and equal to it somewhere, giving the claimed contact. By the Gaussian semigroup and Theorem 1 of the Gaussian criterion, log-concavity at any earlier positive variance would force strict negative curvature at $`s_*`$. The same semigroup argument preserves strict negative curvature for the child from $`s_0`$ to $`s_*`$.

Finally the split equation preserves the matched moments through order $`K`$ by polynomial expansion, and adding the same Gaussian variance preserves the agreement. Given $`U=u`$, the smoothed output has the law
```math
 b(u)+uZ_1+vZ_2+G_{2s_*uv},\qquad Z_1,Z_2\sim h
```
with independent inputs and independent Gaussian noise of the indicated variance, since $`u^2+v^2+2uv=1`$. Each conditional density has strictly negative log curvature. Indeed convolution of two such Gaussian-smoothed densities preserves this sign. For densities $`p_1,p_2`$ the log curvature of their convolution at $`y`$ is the covariance of their scores evaluated at $`z,y-z`$ under density proportional to $`p_1(z)p_2(y-z)`$. This follows by placing one of the two derivatives on each factor. The scores vary strictly in opposite directions. The mixture differentiation at the start is justified since each conditional law is also a bounded random variable plus a Gaussian of common variance $`s_*`$. This completes the proof.
