# Two restrictions on Gaussian contacts from exponential tilting

**Research note · 8 December 2026.** Assume the hypotheses of [Theorem 2 of the Gaussian test](gaussian-criterion.md). They apply to the split laws in the entropy normalization, including the [limit at zero](beta-zero.md). Write
```math
 K(t)=\log\mathbb E e^{tX},\quad p_t(x)=e^{tx-K(t)}f(x),\quad
 \mu_t=K'(t),\quad \sigma_t^2=K''(t).
```
Let $`q_t`$ be the density of $`W=(X-\mu_t)/\sigma_t`$ under $`p_t`$. The two results use different choices of tilt for a given Gaussian weight.

## A centered test with variance between zero and one

**Theorem 1.** The density $`f`$ is log-concave if and only if, for every real $`t`$ and every $`0<r<1`$,
```math
 \operatorname{Var}_{t,r}(W)<r,\qquad
 dQ_{t,r}(w)\ \propto\ e^{-w^2/(2r)}q_t(w)\,dw .
```
Here the variance is taken under $`Q_{t,r}`$. Equivalently one can exclude equality with zero posterior third central moment. When looking for such a contact the posterior mean $`b`$ must satisfy $`b^2<1-r`$.

**Proof.** For each Gaussian observation $`y`$ of variance $`s>0`$ there is exactly one real $`t`$ satisfying $`y=\mu_t+st`$. The right side increases with derivative $`\sigma_t^2+s>0`$ and ranges over the line. Completing the square identifies the original posterior with $`Q_{t,r}`$ after standardization, for $`r=s/\sigma_t^2`$. Conversely every pair $`t,r`$ arises this way.

Put $`A=\int e^{-w^2/(2r)}q_t(w)\,dw`$. Because the prior has second moment one, strict Jensen inequalities under the prior and posterior give
```math
 e^{-1/(2r)}<A,\qquad
 e^{\mathbb E_{t,r}W^2/(2r)}< A^{-1}.
```
Thus $`\mathbb E_{t,r}W^2<1`$. Any failure of the strict variance inequality requires $`r+b^2<1`$. The [Gaussian test](gaussian-criterion.md) now gives both equivalences. This argument is uniform in the parameter and needs no numerical tail cutoffs. It still leaves the full range of tilts to be checked.

## A necessary high level with four crossings

**Theorem 2.** If $`f`$ fails log-concavity, there exist a real $`t`$ and a height $`k>1/\sqrt{2\pi e}`$ such that $`q_t-k`$ changes sign at least four times. Consequently it suffices to check that each standardized tilt has connected strict upper level sets at heights above $`1/\sqrt{2\pi e}`$. This condition is also necessary, since exponential tilting and positive affine changes preserve log-concavity.

**Proof.** Choose a last Gaussian contact $`s,y`$ from [Theorem 2 of the Gaussian test](gaussian-criterion.md). Denote the posterior mean by $`m`$. Now choose $`t=(y-m)/s`$ and put $`r=s/\sigma_t^2`$, $`z=(m-\mu_t)/\sigma_t`$. The posterior in standardized coordinates is proportional to
```math
 q_t(w)\exp(-(w-z)^2/(2r)).
```
It has mean $`z`$, variance $`r`$ and zero third central moment. The function $`H=q_t*\varphi_r`$ is log-concave by the last-contact property. Indeed before standardization
```math
 (p_t*\varphi_s)(x)=e^{tx-K(t)+st^2/2}(f*\varphi_s)(x+st).
```
Since $`H'(z)=0`$, the value $`k=H(z)`$ is its global maximum. With $`B=\sqrt{2\pi r}\,k`$, Jensen under the posterior and the prior respectively gives
```math
 B^{-1}>e^{1/2},\qquad B\ge\sqrt{2\pi r}\,H(0)>e^{-1/(2r)}.
```
Hence $`r<1`$. Further Gaussian convolution cannot increase the supremum, so
```math
 k\ge (q_t*\varphi_1)(0)>1/\sqrt{2\pi e}.
```
Finally for $`j=0,1,2,3`$ the posterior moments just listed give
```math
 \int_{\mathbb R} (w-z)^j\,[q_t(w)-k]\,\varphi_r(w-z)\,dw=0 .
```
If the difference had at most three sign changes, a polynomial of degree at most three with roots at the sign transitions could make its product with the difference nonnegative and positive on a nonempty open set. For a zero interval one may place the root anywhere in the interval. The integral against the strictly positive Gaussian would then be positive, a contradiction.

The height here refers to the standardized **tilted** density. The result does not permit discarding a small tail of the original distribution. A tilt can move that tail to the center.

## A sharper height if the tilt may change

One can raise the height bound to $`1/\sqrt{12}`$ if the tilt need not be the one at the last contact. In fact it suffices to exclude a tilt with two global maxima separated by a lower value.

To see this, suppose $`\log f`$ has a strict chord violation at $`l<x<r`$. Then $`x`$ cannot maximize $`\log f(z)+tz`$ for any $`t`$. The maxima of this expression on $`z\le x`$ and on $`z\ge x`$ are continuous in $`t`$. Indeed the tail assumptions force the objective to tend to $`-\infty`$ uniformly on bounded tilt intervals. For sufficiently negative $`t`$ the left maximum wins by comparison with $`l`$, using boundedness of $`f`$ on the right. For sufficiently positive $`t`$ the right one wins by comparison with $`r`$. At a tie the two maximizers strictly straddle $`x`$. This proves the assertion in one direction, and log-concavity gives the converse.

Standardize the tied density to $`q_t`$ and write $`M=\sup q_t`$. For $`d=1/(2M)`$ we have
```math
 \int (w^2-d^2)\left[q_t(w)-M\mathbf1_{\{|w|\le d\}}\right]dw>0,
 \qquad 1>\frac1{12M^2}.
```
The integrand is nonnegative and strictly positive outside the interval. Thus the two maxima have height $`M>1/\sqrt{12}`$, and levels sufficiently close to $`M`$ from below give four crossings above that bound. The constant cannot be increased for general densities under the hypotheses here. Take densities proportional to $`\exp(-x^{2n}+x^2/n)`$, $`n\ge2`$. They have positive log curvature at zero and, after standardization, maximal heights tending to $`1/\sqrt{12}`$ **at tilt zero**. To see why no other tilt rescues a larger universal crossing bound, four crossings require at least three stationary points. The two extrema of the original score are at $`\pm[n^2(2n-1)]^{-1/(2n-2)}`$ and have absolute values at most $`2/n`$. Thus the offending tilts satisfy $`|t|\le2/n`$. Uniformly for these tilts, the unnormalized suprema tend to one, and the normalizers and first two moments converge to those of the constant density one on $`[-1,1]`$ before normalization. This follows by dominated convergence, using $`e^{-x^4+x^2/2+|x|}`$ for $`|x|\ge1`$, and bounding the exponent above by $`3/n`$ inside that interval and by $`-1+3/n`$ outside it for $`n`$ large. The standardized maximal heights therefore converge uniformly to $`1/\sqrt{12}`$.
