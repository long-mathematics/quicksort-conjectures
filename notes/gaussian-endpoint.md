# An explicit score exclusion at the critical beta endpoint

**Research note · 8 December 2026.** Proposed proof awaiting independent review. Let $`f`$ be the density of the [critical endpoint law](beta-zero.md) $`Y_0`$. Put $`h=f*\varphi_s`$ for Gaussian variance $`s\ge0`$, taking $`h=f`$ for $`s=0`$. For $`0<u<1`$ write $`v=1-u`$, $`H=H(u)=-u\log u-v\log v`$, and let $`g_u`$ be the density of
```math
 uY_0^{(1)}+vY_0^{(2)}-H+\sqrt s\,G,
```
where the copies and standard Gaussian are independent. Equivalently $`g_u`$ is the density of $`uA+vB-H+\sqrt{2suv}\,G`$ where $`A,B`$ are independent with common density $`h`$. Write $`r=(\log h)'`$.

**Claim.** Suppose $`h`$ is log-concave.

* If $`s=0`$ then $`r(y)\le-2`$ implies $`r'(y)<0`$.
* If $`s>0`$, there can be no zero-curvature contact $`r'(y)=0`$ with $`T=-r(y)>0`$, $`R=T\sqrt s\le1`$ and
```math
 (T-2)H(R^2/10)>R^2 .
```
In particular, for each $`\epsilon>0`$ this excludes all such contacts with $`T\ge2+\epsilon`$ and sufficiently small $`T\sqrt s`$. For $`0<R\le1`$ the simpler condition $`T\ge5.1`$ suffices, since $`H(x)/x`$ decreases and $`H(1/10)>1/3.1`$.

The claim uses log-concavity at the tested smoothing variance. In particular it applies at the last variance in the [Gaussian criterion](gaussian-criterion.md). It leaves a range of right scores and the other side of the density unresolved.

## The differentiated stationary equation

Put $`d=\pi^2/6`$ and $`\nu(du)=du/(2uv)`$. The endpoint equation and Gaussian convolution give
```math
 d h'(y)=\int_0^1 [g_u(y)-h(y)]\,\nu(du),\qquad
 d h(y) r'(y)=\int_0^1 [g_u'(y)-r(y)g_u(y)]\,\nu(du).
```
For the second equation differentiate the first and subtract $`r(y)`$ times the first. The differentiation is justified by the same translation and dilation bounds used in [the proof of endpoint positivity](beta-zero.md#strict-positivity-at-the-endpoint), applied also to the first derivative. With $`u\le1/2`$ the uniform error in either derivative comparison of order zero or one is $`O(u+H(u))`$ before smoothing and hence also afterwards.

It suffices to prove
```math
 g_u'(y)/g_u(y)<-T,\qquad 0 < u<1/2.
 \tag{1}
```
Symmetry covers the other half, and the single balanced split has zero measure.

## A comparison of scores under convolution

For two densities $`p,q`$ say that $`p\preceq q`$ if
```math
 p(x)q(y)\ge p(y)q(x)\qquad(x < y).
```
This is likelihood-ratio order and allows the upper density to have a left cutoff. It is preserved by common positive scaling, translation, and multiplication of both densities by the same positive function followed by normalization. Where both densities are positive and differentiable it implies $`(\log p)'\le(\log q)'`$.

If $`k`$ is log-concave, then $`p*k\preceq q*k`$. Indeed the difference of products in the defining inequality for the convolutions is the integral over $`b<c`$ of
```math
 [p(b)q(c)-p(c)q(b)]
 [k(x-b)k(y-c)-k(x-c)k(y-b)]\,db\,dc .
```
Both brackets are nonnegative, the second by log-concavity since the first pair of arguments has the same sum and is less spread apart. This remains valid for zero values by the interval support property. One may thus replace independent summands one at a time by larger ones in this order, provided the other summands have log-concave densities. In our use, first replace one child using the other, then the second using the replacement, then convolve both sides with the Gaussian.

At $`r(y)=-T<0`$ log-concavity gives
```math
 \mathcal L(A-y)\preceq\mathrm{Exp}(T)
```
in density notation, where the rate is $`T`$. In fact the ratio of the exponential density to $`h(y+x)`$ is zero on $`x<0`$ and nondecreasing for $`x>0`$.

## Exponential comparison for both children

Replace both centered children by these exponentials. Tilt their scaled sum plus the independent Gaussian by $`e^{T x}`$ and then multiply the variable by $`T`$. The two tilted, scaled summands now have exponential rates
```math
 \alpha=u/v,\qquad \beta=v/u .
```
The Gaussian contribution has variance $`\tau=2uvR^2`$ and mean $`\tau`$ (set $`R=0`$ if $`s=0`$). By score comparison (1) follows if the density of the sum of these two exponentials and a centered Gaussian of variance $`\tau`$ is strictly decreasing at
```math
 w=TH-\tau .
```

With no Gaussian, the density on the positive axis is a positive constant times $`e^{-\alpha w}-e^{-\beta w}`$. With a Gaussian it is the same constant times $`V_\alpha(w)-V_\beta(w)`$, where
```math
 V_b(w)=e^{-bw+b^2\tau/2}\Phi(w/\sqrt\tau-b\sqrt\tau)
```
and $`\Phi`$ is the standard normal distribution function. Since $`V_b'=-bV_b+\varphi_\tau`$ and the normal distribution function decreases in $`b`$, a sufficient condition for a strictly negative derivative is
```math
 (\beta-\alpha)\left(w-\tfrac12(\alpha+\beta)\tau\right)>\log(\beta/\alpha).
```
The same condition works at $`\tau=0`$ by direct differentiation. As $`\tau(1+(\alpha+\beta)/2)=R^2`$, this becomes
```math
 TH-R^2>\frac{2uv\log(v/u)}{v-u}.
 \tag{2}
```
The right side is strictly less than $`2H`$. Indeed
```math
 (v-u)H-uv\log(v/u)=u^2\log u-v^2\log v>0
```
since this last function has second derivative $`2\log(u/v)<0`$ and vanishes at both ends of $`[0,1/2]`$. This proves the unsmoothed claim and proves (1) for $`s>0`$ whenever $`u\ge R^2/10`$ under the claimed hypotheses.

## A sharper comparison for very small children

Suppose $`s>0`$ and $`r'(y)=0`$. Since $`r'\le0`$ everywhere we have $`r''(y)=0`$. Under the posterior law proportional to $`f(x)e^{-(x-y)^2/(2s)}\,dx`$ the variable $`Z=(x-m)/\sqrt s`$ therefore satisfies
```math
 \mathbb E Z=\mathbb E Z^3=0,\qquad \mathbb E Z^2=1,
 \qquad m=y-sT ,
```
by the conditional-moment identities. Write $`M(t)=\mathbb E e^{tZ}`$. We have $`M''(t)\ge M(t)`$ since
```math
 (z^2-1)(e^{tz}-\cosh t-z\sinh t)\ge0
```
by convexity in $`z`$ and the chord between $`-1,1`$. On taking expectations the two subtracted terms vanish by the moment equalities. Thus $`M'(t)\cosh t-M(t)\sinh t`$ is nondecreasing and vanishes at zero, so $`M'/M\le\tanh t`$ on $`t\le0`$.

Define
```math
 P(t)=
 \begin{cases}
 e^{-t^2/2}\cosh t,&t<0,\\  1,&t\ge0.
 \end{cases}
```
This is log-concave, with continuous logarithmic derivative satisfying
```math
 0\le(\log P)'(t)\le(-t)_+^3/3
```
by $`x-\tanh x=\int_0^x\tanh^2 v\,dv\le x^3/3`$ for $`x\ge0`$. Now
```math
 \frac{h(y+\sqrt s\,t)}{h(y)}=e^{-Rt-t^2/2}M(t).
```
For negative $`t`$ use $`M'/M\le\tanh t`$, and for positive $`t`$ use log-concavity of $`h`$. Together they show that $`(B-y)/\sqrt s`$ is below the density proportional to $`e^{-Rt}P(t)`$ in likelihood-ratio order.

Take $`0<u<R^2/10`$. Use the ordinary exponential comparison for $`(A-y)/\sqrt s`$ and this sharper comparison for $`(B-y)/\sqrt s`$. Work in units of $`\sqrt s`$ and tilt the sum by $`e^{Rx}`$. Independent tilting leaves the small child with law $`E\sim\mathrm{Exp}(vR)`$, the large child with density proportional to $`q(z)=e^{-uRz}P(z)`$, and a Gaussian of mean $`2uvR`$ and variance $`2uv`$. Thus we need a strictly negative derivative of
```math
 D(z)=\mathbb E q(z-W),\qquad
 W=\frac uv E+\sqrt{\frac{2u}{v}}G
```
at $`z=(H/\sqrt s-2uvR)/v`$, with $`G`$ an independent standard normal. This argument is positive since $`TH>2uvR^2`$ by $`T>2`$, $`R\le1`$ and $`H\ge 2uv`$. It suffices to prove $`D'(0)<0`$ because $`D`$ is log-concave by convolution. To deduce the convolution property from the likelihood-ratio calculation above, observe that a log-concave density is below all its positive translates in this order. Convolving with another log-concave density preserves these comparisons, which give log-concavity of the convolution by the midpoint inequality.

Tilt the law of $`W`$ by $`e^{uRW}`$ and denote expectation by $`\mathbb E_*`$. Differentiation and the bound on $`(\log P)'`$ give
```math
 \frac{D'(0)}{\mathbb E e^{uRW}}
 \le -uR\,\mathbb E_*P(-W)+\tfrac13\mathbb E_* (W_+)^3.
 \tag{3}
```
Under this tilt $`W`$ is the sum of an exponential of mean $`u/((v-u)R)`$ and an independent Gaussian of mean $`2u^2R/v`$ and variance $`2u/v`$. In units of $`\sqrt u`$ these two means are respectively at most $`0.4`$ and $`0.071`$ and the Gaussian standard deviation is at most $`1.5`$, by $`u<R^2/10\le1/10`$. Hence $`W_+/\sqrt u`$ is stochastically bounded by
```math
 J=0.4E_1+0.071+1.5 G_+
```
with $`E_1`$ an independent unit exponential. Expanding the powers with $`\mathbb E G_+=1/\sqrt{2\pi}`$, $`\mathbb E G_+^2=1/2`$ and $`\mathbb E G_+^3=\sqrt{2/\pi}`$ gives $`\mathbb E J^2<2.2`$ and $`\mathbb E J^3<5.6`$. Since $`P(-W)\ge1-W_+^2/2`$, the right side of (3) is at most
```math
 uR\left[-1+1.1u+\frac{5.6\sqrt u}{3R}\right]<0 .
```
This proves (1) also on the remaining range, completing the proof.

## Consequence for small positive parameters

There exists $`a_0>0`$ such that the following holds for $`0\le a\le a_0`$ in the same entropy normalization $`Y_a=\mu_a X_a`$ for positive parameters. If $`h=f_a*\varphi_s`$ is globally log-concave, $`s\ge0`$, it has strictly negative log curvature at every point with
```math
 T=-(\log h)'(y)\ge5.1,\qquad T\sqrt s\le1 .
```
For $`s=0`$ alone one can replace 5.1 by 2.

Indeed, if a sequence of counterexamples had parameters tending to zero, the contact positions would stay bounded. For positive variances this follows from the uniform compactness proof in the [Gaussian criterion](gaussian-criterion.md#why-a-zero-third-moment-can-be-required). For zero variance it follows from the uniform [left](beta-left-zero.md) and [right](beta-right-curvature.md) tail theorems. The variances are bounded by the displayed constraints. Take a subsequence along which positions and variances converge. By the [uniform derivative convergence at zero](beta-zero.md), the smoothed densities and their first two derivatives converge locally uniformly to their endpoint counterparts, also when the limiting variance is zero. Indeed convolution contracts the supremum norm, and the endpoint derivatives are bounded and uniformly continuous. Global log-concavity passes to the limit, as do the score bounds and equality of log curvature to zero by positivity. This contradicts the endpoint result. The same reasoning proves the assertion restricted to zero variance.

## A right-hand score comparison without a global shape assumption

At zero parameter and zero smoothing the score comparison can be made using only the density to the right of the tested position. Suppose
```math
 r_0(y)=-T\le-2,\qquad r_0(z)\le-T\quad(z\ge y).
```
Then $`r_0'(y)<0`$. Here $`r_0=(\log f_0)'`$. The density to the left of $`y`$ can have arbitrary shape.

To prove this, fix $`0<u<1/2`$. The score of $`g_u`$ at $`y`$ is that of $`u(Y_1-y)+v(Y_2-y)`$ at the positive argument $`H(u)`$. Partition the convolution according to which centered children are positive. Two negative children give density zero near this argument. When the first child is negative the second must be positive. Differentiate on the second child's density, keeping the first integrated over its fixed negative half-line. Its logarithmic derivative is at most $`-T/v<-T`$ there by hypothesis. The reflected case gives the bound $`-T/u<-T`$.

For a positive child, the function $`k(z)=e^{Tz}f_0(y+z)`$ is bounded and nonincreasing on $`[0,\infty)`$. Thus its unnormalized density on that half-line is a positive mixture of the functions $`e^{-Tz}\mathbf1_{[0,M]}(z)`$. Use the Stieltjes measure $`-dk`$ and an atom of mass $`k(\infty)`$ at $`M=\infty`$. Each truncated exponential is below a full exponential in likelihood-ratio order. For each pair of truncations the scaled convolution is below the scaled convolution of two full exponentials in the same order. To prove this replace one child at a time, using the log-concavity of the truncated exponentials and full exponentials in the [convolution comparison](#a-comparison-of-scores-under-convolution). A positive mixture preserves the inequality relative to a fixed comparison density, by linearity of its two-point definition. Hence the positive-positive contribution has score at most that of the full exponential convolution at $`H(u)`$. To differentiate the comparison one first integrates its two-point inequalities over the cutoff measures. That score is strictly below $`-T`$ by (2) with $`R=0`$ and $`T\ge2`$. The positive-positive density is differentiable on the open positive half-line by integration of the smooth positive child densities over a finite interval with moving endpoint.

Summing the four contributions gives $`g_u'(y)<-Tg_u(y)`$. The [differentiated stationary equation](#the-differentiated-stationary-equation) now yields $`r_0'(y)<0`$.

### Stability of the right-hand shape near zero

Suppose $`r_0(d)<-2`$ at a fixed position $`d`$. Exactly one of the following alternatives holds in entropy units.

* The endpoint and every sufficiently small positive parameter have strictly negative log curvature throughout $`[d,\infty)`$.
* At the endpoint there exists $`z>d`$ with $`r_0(z)>-2`$. For every sufficiently small positive parameter the score rises from below $`-2`$ at $`d`$ to above $`-2`$ at the same $`z`$. In particular log curvature is positive somewhere between these two fixed positions.

Indeed if $`r_0\le-2`$ on the ray, it cannot increase there. Otherwise take $`x_1<x_2`$ with $`r_0(x_2)>r_0(x_1)`$. The maximum of the score on $`[x_1,\infty)`$ is attained in the interior since $`r_0\to-\infty`$ by the right tail theorem and finite exponential moments of every order. At a maximizer its derivative vanishes, contradicting the comparison just proved. The score is therefore nonincreasing on the ray. Each point satisfies the comparison hypotheses, giving strictly negative log curvature everywhere on the ray. This strict sign persists at all sufficiently small parameters by the [common right-tail cutoff](beta-right-curvature.md) and [compact convergence of two derivatives](beta-zero.md). In the other case the two strict score inequalities persist by the same compact convergence. The proof gives a dichotomy without requiring that the density already be globally log-concave at any parameter near zero.

The [verified endpoint window](beta-zero-window.md) supplies $`d=5`$, with score below $`-2.15`$ there. Thus right-hand log-concavity has constant status for all sufficiently small positive parameters. Which of the two alternatives holds for the entire ray has not been determined by this calculation.

There is a second consequence for the full density. For every sufficiently small $`a\ge0`$, global log-concavity is equivalent to nonpositive log curvature on the set $`r_a>-2`$. Under that condition the curvature is strictly negative at every remaining point. At zero, a positive-curvature point with score at or below $`-2`$ would force a later excursion above $`-2`$. Indeed either the score rises through that level immediately, or the interior-maximum argument just given forces the excursion. Between two successively attained intermediate levels above $`-2`$ there is then a point of positive curvature with score above $`-2`$, by the mean value theorem applied after the last crossing of the lower level. This contradicts the restricted sign hypothesis. The endpoint law is therefore globally log-concave, and the record-score comparison gives strict curvature at the remaining points. For a sequence of positive parameters decreasing to zero, the restricted sign hypothesis passes to every point with $`r_0>-2`$ by continuity. A failure of strict negativity at scores at or below $`-2`$ stays in a fixed compact set by the two common tail cutoffs. Its subsequential limit contradicts the endpoint result. This proves the consequence.

### Where a subcritical return near zero would have to occur

There are constants $`a_0>0`$ and $`K>13/4`$ with the following property. At any globally log-concave parameter $`0<a<a_0`$, every zero of the original log curvature lies in
```math
   -K < y < -13/4,\qquad r_a(y)>27.07 .
```
This applies in particular at any return from an interval of failures. Indeed the [endpoint certificate](beta-zero-window.md) and continuity give strictly negative curvature throughout $`[-13/4,5]`$ and the stated strict score bounds at its ends. The [common left tail](beta-left-zero.md) gives the finite lower cutoff. On the ray to the right of 5, global log-concavity forces the score to stay below $`-2`$. The unsmoothed [score exclusion for small parameters](#consequence-for-small-positive-parameters) then gives strictly negative curvature there. The lower bound for the score on the remaining left interval follows from monotonicity. At a positive right endpoint of a failing component at least one zero exists, by the two common tail cutoffs, compactness and continuity.

Every such contact lies below rank $`5.493\cdot10^{-13}`$. Indeed the [direct inversion of the distribution function](beta-zero-window.md#inverting-and-transferring-the-curvature-bound) proves $`F_0(-13/4)<5.493\cdot10^{-13}`$. Weak convergence preserves the strict bound at every sufficiently small positive parameter, independently of log-concavity.

The [two equal-score witnesses](return-chords.md#two-positions-at-zero-smoothing) can also be localized. If $`b`$ is a return in this parameter range, there are arbitrarily close parameters below $`b`$ where the two consecutive roots in (3) of that note both have ranks below $`5.493\cdot10^{-13}`$ and common score above $`27.07`$. To see this, take a sequence of positive-curvature points on the failing side approaching $`b`$. The common tail cutoffs give a subsequence converging to a zero of the curvature at $`b`$. Choose an open spatial interval around that zero with closure strictly to the left of $`-13/4`$ and scores strictly above $`27.07`$ at $`b`$. By continuity, a smaller rank interval around its central rank stays within the chosen spatial interval for parameters close to $`b`$. For arbitrarily close failing parameters it contains an open set of rank pairs with reversed score ordering. Apply the crossing argument of (3) within this rank interval. All intermediate preimages used to select the consecutive pair stay between the two ranks.

### A right-tail failure would force the score above −6/35

In the second right-hand alternative at $`d=5`$, the endpoint score must rise from below $`-2.15`$ to **above $`-6/35`$** at a fixed point beyond 5. The same two strict bounds then hold for all sufficiently small positive parameters.

To see the effect of the distance from the certified interval, suppose $`c\le y`$, $`r_0(y)=-T<0`$ and $`r_0(z)\le-T`$ for all $`z\ge c`$. Center each child at $`c`$ in the one-sided comparison above. The convolution is now evaluated at $`y-c+H(u)>0`$. The mixed contributions still have score strictly below $`-T`$, and the same truncated-exponential mixtures bound the positive-positive score. By (2) at zero smoothing, we obtain $`r_0'(y)<0`$ provided

```math
 T(y-c+H(u))>B(u),\qquad
 B(u)=\frac{2uv\log(v/u)}{v-u},\qquad 0 < u<1/2.
```

Here $`B<2H`$ as proved above, and $`B\le1`$. More precisely, writing $`w=v-u`$ and using the power series for $`\mathrm{arctanh}w`$ gives

```math
 B=(1-w^2)\mathrm{arctanh}(w)/w
   =1-\sum_{k\ge1}\frac{2w^{2k}}{(2k-1)(2k+1)}
   \le 1-2w^2/3.
```

Also $`\log2-H=u\log(2u)+v\log(2v)\le w^2`$ by $`\log x\le x-1`$. Consequently the displayed comparison holds whenever $`0<T\le2`$ and $`T(y-c+1/2)\ge1`$, since $`B-TH<(1-T/2)B\le1-T/2`$. For $`T\le2/3`$ it also holds if $`T(y-c+\log2)>1`$, since $`B-TH\le1-T\log2`$.

If the right-hand strict curvature bound fails, the preceding alternative gives an interior maximizer $`y>5`$ of the score on $`[5,\infty)`$ with $`r_0(y)>-2`$. Suppose this maximum is $`-T\le-6/35`$. The [interior score certificates](beta-zero-window.md) and strict decrease of the score through 5 give $`r_0(z)\le-T`$ on $`[c,5]`$ with the following choices. The definition of the maximum gives the same bound beyond 5.

| Range of $`T`$ | $`c`$ | Certified upper bound for $`r_0(c)`$ |
| --- | ---: | ---: |
| $`[6/35,19/100]`$ | $`-11/64`$ | $`-0.19`$ |
| $`[19/100,2/5]`$ | $`0`$ | $`-0.4`$ |
| $`[2/5,1]`$ | $`3`$ | $`-1`$ |
| $`[1,2)`$ | $`9/2`$ | $`-2`$ |

In the first row, $`5+11/64+\log2>35/6`$, using $`\log2>2/3`$. In the other three rows $`T(5-c+1/2)\ge1`$. The comparison therefore gives $`r_0'(y)<0`$ in every case, contradicting interior maximality.

In particular, for every sufficiently small $`a\ge0`$, global log-concavity is **equivalent to nonpositive log curvature wherever $`r_a>-6/35`$**. Under this condition the curvature is strictly negative at every point with $`r_a\le-6/35`$. Indeed a failure on the right would force the score to rise through two levels strictly above $`-6/35`$. Between the last visit to the lower level and the first subsequent visit to the higher one, the mean value theorem gives positive curvature at a score above the threshold. To the left of $`-13/4`$, a score at or below the threshold would likewise have to rise to $`r_a(-13/4)>27.07`$. The intervening certified interval has strict negative curvature throughout. Whether a right-hand excursion of the required size actually occurs remains open.

## Unequal splits at a possible left contact

The shift by the split entropy also explains a limitation of the right-hand argument. At the endpoint suppose $`r_0'(y)=0`$ and $`r=r_0(y)>0`$. Then a sufficiently unequal split gives a strictly positive summand in the differentiated stationary equation. More precisely,
```math
  g_u'(y)-r g_u(y)=u r f_0(y)+O_y\big(u^2(1+\log^2 u)\big)
  \qquad(u\downarrow0).
```
Indeed write $`v=1-u`$, let $`Y`$ have the endpoint law, and put $`d=(H(u)+u(y-Y))/v`$. The left side is $`v^{-2}\mathbb E[f_0'(y+d)-vr f_0(y+d)]`$. The function $`f_0'-r f_0`$ and its first derivative vanish at $`y`$ by the two score identities. Its bounded second derivative and $`\mathbb E d^2=O_y(u^2(1+\log^2u))`$ control that part of the expectation. The remaining term is $`u r f_0(y)+O_y(u^2(1+|\log u|))`$ after the factor $`v^{-2}`$. Since the folded integral is zero at such a contact, continuity forces the summand to be strictly negative on some interval of interior splits. Excluding left contacts therefore requires a comparison of the contributions across split sizes.

For a positive parameter at which the unsmoothed density is globally log-concave, the sign change in the conditional score has an even simpler explanation. As $`u\downarrow0`$ the [conditional density and its first derivative](split-contact.md#conditional-regularity-and-the-split-flux) tend to those of $`f_a(y-\mu_a)`$. Since $`\mu_a>0`$ and the analytic log density has strictly decreasing score, the limiting difference $`f_a(y-\mu_a)(r_a(y-\mu_a)-r_a(y))`$ is positive for every $`y`$. Its beta-weighted average over all splits is zero by differentiation of the density recursion. Again some interior splits contribute strictly negatively.
