# Local shapes at a transition and the first rank that detects it

**Research note · 8 December 2026.** Proposed proof awaiting independent review. The [parameter argument](parameter-count.md) gives finitely many transitions on compact intervals away from zero. Here we describe a neighborhood of each one. An interval of positive log curvature has a width of rational order in the parameter displacement. The least size of a [deletion test](rank-deletion.md) detecting failure is asymptotically a constant times the inverse square of the largest such width. We give the constant below. These conclusions do not identify the number of transitions.

Use $`X=-Y_a`$ as in the [entropy rank test](entropy-ranks.md), with density $`f_a`$, distribution function $`F_a`$, quantile $`Q_a`$, score $`r_a=(\log f_a)'`$ and log curvature $`L_a=r_a'`$. Fix $`b>0`$ where $`f_b`$ is log-concave and where one side of $`b`$ consists locally of failures. This includes $`b=b_{\rm first}`$ if the first failure parameter is positive. Approach $`b`$ on the chosen failing side, writing $`\delta=|a-b|`$. Let $`w(a)`$ be the greatest length of an interval component of $`\{x:L_a(x)>0\}`$. Define
```math
 A(a)=\int_{\mathbb R}[L_a(x)]_+\,dx,\qquad
 N_{\min}(a)=\min\{N\ge2:\min_{1\le k<N}g_{N,k}(a)\le0\}.
```
The same conclusions hold with $`<0`$ in place of $`\le0`$.

**Theorem.** There are positive constants $`c,C,\Lambda`$ and positive rational numbers $`\beta,\gamma`$ such that
```math
 w(a)\sim c\delta^\beta,\qquad A(a)\sim C\delta^\gamma,\qquad
 N_{\min}(a)w(a)^2\longrightarrow \Lambda .
 \tag{1}
```
The constant $`\Lambda`$ depends only on the local spatial profiles and the density heights and quantiles at the contacts. The same transition in the dimensionless quantity $`n w(a)^2`$ holds for the actual finite-tree rank probabilities as $`a\to b`$ and $`n\to \infty`$.

## Quasianalytic root branches

We record the regularity details because real analyticity in the parameter has not been established. Work in the Denjoy–Carleman class $`\mathcal C`$ with bounds $`C^{j+1}j! M_j`$ on derivatives of total order $`j`$ on compact sets, where $`M_j=[\log(e+j)]^j`$. Here $`M_j`$ excludes the factorial. This sequence is log-convex by the convexity of $`s\log\log(e+s)`$, and $`M_{j+1}/M_j\sim\log j`$. Thus
```math
 \sup_{j\ge1}(M_{j+1}/M_j)^{1/j}<\infty,\qquad
 \sum_{j\ge0}\frac{M_j}{(j+1)M_{j+1}}=\infty .
```
By [A. Rainer, *Quasianalytic multiparameter perturbation of polynomials and normal matrices*, Trans. Amer. Math. Soc. **363** (2011), 4945–4977, §§3–4, Proposition 4.3](https://www.tuwien.at/mg/arainer/wp-content/uploads/2025/03/root-qa-ext.pdf#page=8), this is a quasianalytic ring closed under composition, differentiation, division by a coordinate when the function vanishes there, and the implicit function theorem. In particular reciprocals of nonvanishing functions are allowed. Complex-valued functions are treated by their real and imaginary parts. One-variable germs in this class are either zero germs or have a first nonzero Taylor coefficient. We will only use finite Taylor expansions.

The Fourier bounds (3)–(5) of the [parameter argument](parameter-count.md#a-shrinking-complex-neighborhood-with-fourier-decay) give this regularity jointly in the real parameter and the real and imaginary parts of the spatial variable on a narrow complex strip. Indeed the extra exponential in the inverse transform for complex positions just reduces the available Fourier decay rate, and imaginary derivatives insert the same powers of frequency as real derivatives. The analytic change of scale from the density of the original limit to $`f_a`$ preserves these conclusions locally near any compact real box with positive parameters. The density is holomorphic in the spatial variable. By positivity on the real box, on a sufficiently small complex neighborhood in that variable we may form $`L_a`$ and its spatial derivatives by quotients with nonzero denominators.

Here is the precise root construction. It is a one-parameter version of the polynomial argument in [Rainer, Theorem 6.7](https://www.tuwien.at/mg/arainer/wp-content/uploads/2025/03/root-qa-ext.pdf#page=14). Let $`x_0`$ be a real zero of $`L_b`$ of spatial multiplicity $`m`$. Take a small circle about $`x_0`$ enclosing no other zero, with $`L_b`$ nonzero on it. For nearby real $`a`$ there are exactly $`m`$ zeros inside, counted with multiplicity. Their power sums of orders $`j=1,\ldots,m`$ are
```math
 \frac1{2\pi i}\oint z^j\frac{\partial_z L_a(z)}{L_a(z)}\,dz .
```
These are in $`\mathcal C`$ as functions of $`a`$ by the uniform derivative bounds on the fixed contour. Newton's identities give the monic polynomial of the zeros with coefficients in $`\mathcal C`$. Dividing $`L_a`$ by that polynomial gives a holomorphic nonzero factor in the disk, continuous in $`a`$ on smaller disks by the Cauchy formula on the original circle. This argument needs no general preparation theorem in a quasianalytic class.

On either side separately there is a positive integer $`q`$ such that, on writing $`a=b\pm t^q`$ for small $`t\ge0`$, all $`m`$ roots are $`\mathcal C`$ functions of $`t`$ extending across zero. To see this, translate the roots to have mean zero and use induction on the degree. Disjoint root groups at the initial parameter can be factored separately by the same contour argument. When all initial roots coincide, the centered polynomial has the form
```math
 z^m+\sum_{j=2}^m c_j(s) z^{m-j},\qquad c_j(0)=0 ,
```
where $`s`$ is the nonnegative displacement on the chosen side, with coefficients defined on a neighborhood of zero. If all the coefficients vanish identically the centered roots are zero. Otherwise set $`p/q_0=\min_j \operatorname{ord}_0(c_j)/j`$ in lowest terms, omitting zero germs. Substitute $`s=t^{q_0}`$ and $`z=t^p y`$, then divide by $`t^{p m}`$. The new coefficients extend in $`\mathcal C`$ by coordinate division. At least one is nonzero at zero. The new centered polynomial there has at least two distinct roots, since a single distinct root would have to be zero. Factor and apply the induction hypothesis to smaller degrees, taking common multiples of the needed powers. Undo the scaling and translation. This proves the assertion.

Two branches either agree as germs or separate with a nonzero leading power. The same test on imaginary parts selects the real branches. In particular real roots have fixed order and multiplicities for sufficiently small $`t>0`$. These are statements about local smooth functions of a fractional power. Their formal series need not converge.

## Contacts and opening orders

By the [uniform tail signs](beta-right-curvature.md) all possible failures stay in one compact spatial interval near $`b`$. At $`b`$ the zeros of $`L_b`$ are finite in number, and each has even order with negative leading coefficient. Outside small disks about these zeros the curvature stays strictly negative on the remaining compact set. Take one common $`q`$ for the disks on the chosen side. The signs of $`L_a`$ between successive real branches are fixed for small $`t>0`$. Thus there are finitely many positive components with a fixed ordering and a fixed pairing of endpoints.

Consider one such component $`(l_i,r_i)`$ in a disk of multiplicity $`m`$. Write $`z_j(t)`$ for its disk's $`m`$ complex roots including repetitions. Locally
```math
 L_a(x)=U(a,x)\prod_{j=1}^m(x-z_j(t)),\qquad U(b,x_0)\ne0.
```
Write $`w_i=r_i-l_i\sim c_i t^{d_i}`$ with $`c_i>0`$, $`d_i\ge1`$ integral. Set
```math
 e_{ij}=\min(d_i,\operatorname{ord}_0(l_i-z_j)),\qquad H_i=\sum_j e_{ij},
```
using infinite order for an identically zero difference. Then
```math
 t^{-H_i}L_a(l_i+w_i y)\longrightarrow P_i(y)
 \tag{2}
```
uniformly on bounded real $`y`$-sets. Indeed each factor divided by $`t^{e_{ij}}`$ tends to a nonzero constant or a nonconstant affine polynomial. The limiting real polynomial $`P_i`$ is nonnegative on $`[0,1]`$ and not identically zero. Both endpoints contribute exponents $`d_i`$, so $`2d_i\le H_i\le m d_i`$. The maximum on the component is asymptotic to $`t^{H_i}\max_{[0,1]}P_i`$, and its contribution to $`A(a)`$ is asymptotic to
```math
 c_i t^{d_i+H_i}\int_0^1 P_i(y)\,dy .
```
Taking the largest widths and adding the positive contributions proves the first two equivalents in (1), with $`\beta=\min_i d_i/q`$ and $`\gamma=\min_i(d_i+H_i)/q`$.

**Double contacts.** For multiplicity two, locally $`L_a(x)=U(a,x)((x-m(a))^2-D(a))`$, with $`U<0`$ on the real neighborhood. The center $`m`$ and the squared half-width $`D`$ are in $`\mathcal C`$ before taking powers. If $`D`$ vanishes identically the zero persists locally. Otherwise $`D`$ has finite order $`k`$. An odd $`k`$ opens a positive interval on one side only. An even $`k`$ gives one on both sides or neither, according to the sign of the leading coefficient. Where it opens, the width is $`2\sqrt D`$ and the local integral is asymptotic to $`\frac43 |U(b,x_0)|D^{3/2}`$. In particular a change in sign through a single double contact need not be transverse.

**Persistent multiple roots.** Locally the polynomial discriminant either vanishes identically or has finite order. In the latter case its order on a ramified side is twice the sum of the orders of the pairwise branch differences, by the product formula. If real multiple roots occur arbitrarily close on one side but no real multiple roots occur nearby on the other, the spatial multiplicity at the collision is at least four. In fact the local discriminant must vanish identically, so on the other side a nonreal multiple root and its conjugate are both in the disk. This conclusion is local. It does not require complex roots to continue globally inside the Fourier strip.

## The rank resolution constant

Let $`d=\min_i d_i`$ and use only those components with $`d_i=d`$. For each of these, now use the common scale $`w=w(a)\sim c t^d`$ instead of $`w_i`$. Put
```math
 P_i^*(y)=P_i((c/c_i)y),\qquad f_i=f_b(x_0),\qquad u_i=F_b(x_0),
```
where $`x_0`$ is the limiting contact for that component. Equation (2) holds with $`w`$ and $`P_i^*`$ in place of $`w_i`$ and $`P_i`$. Each $`P_i^*`$ is positive somewhere and strictly negative for sufficiently large $`|y|`$. Indeed the positive set of the rescaled curvature has total length bounded by the number of positive components, since no component has length greater than $`w`$. A limiting polynomial positive on an entire ray would contradict convergence on compact intervals. Its degree is therefore even and its leading coefficient negative.

For a standard normal $`Z`$ let $`\tau_i`$ be the unique positive solution of
```math
 \max_{y\in\mathbb R}\mathbb E P_i^*(y+\sqrt{\tau_i}\,Z)=0,\qquad
 \Lambda=\min_{i:d_i=d}\frac{u_i(1-u_i)}{f_i^2\tau_i}.
 \tag{3}
```
For variance in a compact interval the maxima are on one bounded set, by the leading coefficient. The maximum is continuous and strictly decreasing by further Gaussian averaging of a nonconstant polynomial tending to minus infinity at the ends. It starts positive and eventually becomes negative. For the last assertion bound the polynomial above by $`C_1-C_2 y^{2j}`$ for some $`j\ge1`$, $`C_2>0`$, and use $`\mathbb E(y+\sqrt\tau Z)^{2j}\ge\tau^j\mathbb E Z^{2j}`$.

**Rank statement.** Suppose $`a\to b`$ on the failing side and $`n\to \infty`$, with $`n w(a)^2\to \lambda \in[0,\infty]`$. If $`\lambda<\Lambda`$ all gaps are strictly positive eventually. If $`\lambda>\Lambda`$ at least one gap is strictly negative eventually. Both assertions apply to the infinitesimal gaps with $`N=n+1`$ and to the finite-tree rank probabilities in the [counting experiment](entropy-ranks.md). There is no claim when $`\lambda=\Lambda`$.

### Local averaging of a polynomial profile

The limiting-law gaps in either experiment test the same local average. Let $`j=k-1`$, $`h=1/n`$ for the positive head start and $`h=0`$ for the derivative test. Write
```math
 T_{n,j}(h)=
 \begin{cases}
 N(N+1)(\pi_{n,j+1}(h)-\pi_{n,j}(h))/h,&h>0,\\
 (N+1)g_{N,k},&h=0 .
 \end{cases}
```
For $`j/n\to u\in(0,1)`$ let $`B_n`$ have law $`\operatorname{Beta}(j+2,n-j+1)`$ and put $`x=Q_a(B_n)`$. On a fixed small spatial neighborhood of $`Q_b(u)`$ the quantity averaged to obtain $`T_{n,j}`$ is
```math
 -\frac{f_a(x-h)}{f_a(x)^2}\int_0^1 L_a(x-vh)\,dv .
 \tag{4}
```
This follows by the [adjacent-rank formula](entropy-ranks.md#what-happens-at-the-candidate-threshold) and [deletion identity](rank-deletion.md), since the derivative of $`f_a(Q_a(s)-h)/f_a(Q_a(s))`$ divided by $`h`$ has precisely this form. The expectation in (4) may be restricted to the neighborhood at exponentially small cost. To justify localization, cut off the density ratio smoothly in the uniform variable before differentiating, keeping it unchanged near $`u`$. The ratio is nonnegative with integral one, and the order-statistic densities in the original formulas are exponentially small away from $`u`$. For the infinitesimal test the original score has uniformly bounded integral in absolute value in quantile coordinates. Indeed this integral equals the integral of the absolute density derivative, bounded uniformly by the [compact-parameter density estimates](beta-left-curvature.md#1-real-estimates-and-uniformity). On the fixed cutoff region its derivative is uniformly bounded. Polynomial factors in $`n`$ preserve exponential smallness. The [finite-tree coupling](entropy-ranks.md#why-finite-trees-suffice) also costs exponentially little since the parameters stay away from zero.

With $`s=n^{-1/2}`$ and $`x_n=Q_a(j/n)`$, the basic concentration facts are
```math
 \sqrt n(B_n-j/n) \Longrightarrow \sqrt{u(1-u)}\,Z,\qquad
 \sqrt n(x-x_n) \Longrightarrow \frac{\sqrt{u(1-u)}}{f_b(Q_b(u))}\,Z .
 \tag{5}
```
Indeed $`B_n`$ is the $`(j+2)`$nd order statistic of $`n+2`$ uniforms. Its distribution function at $`v`$ is the probability of at least $`j+2`$ successes in $`n+2`$ trials of probability $`v`$. Substituting $`v=j/n+y/\sqrt n`$ and applying the binomial central limit theorem gives the first limit. The binomial exponential bound gives tails at most $`C e^{-c y^2}`$ for the absolute standardized displacement. The second limit and the local moment bounds follow from the uniform bound and convergence of quantile derivatives on an interior band. We only use moments on that band.

### Detection above the threshold

For $`0<\lambda\le \infty`$ and a component with $`d_i=d`$, choose indices satisfying $`(x_n-l_i)/w\to y`$ for any fixed $`y`$. Rounding the desired quantile to the nearest rank suffices since $`n^{-1}=o(w)`$. Dividing (4) by $`t^{H_i}`$, using (2) and (5), gives
```math
 \frac{T_{n,j}(h)}{t^{H_i}} \longrightarrow -\frac1{f_i}\mathbb E P_i^*\left(y+
 \frac{\sqrt{u_i(1-u_i)}}{f_i\sqrt{\lambda}} Z\right)
 \tag{6}
```
with zero noise for $`\lambda=\infty`$. For domination, factor each spatial difference as in (2). On the chosen neighborhood the quotient $`|L_a(l_i+w z)|/t^{H_i}`$ is bounded by $`C(1+|z|)^m`$, directly from the product and the bounded analytic factor. The standardized variables in (6) have uniformly bounded higher moments there, and $`h/w\to0`$. Also $`t^{H_i}`$ is at least a fixed inverse power of $`n`$ since $`n w^2`$ is bounded below. All exponentially small errors disappear. For $`\lambda>\Lambda`$, choosing a minimizing component and a suitable $`y`$ in (6) proves strict failure.

### Positivity below the threshold

Suppose a nonpositive gap persists along a subsequence with $`\lambda<\Lambda`$. Extract a further subsequence along which $`j/n\to u\in[0,1]`$. The cases $`u=0,1`$ are impossible. In fact the common strict tail signs give a fixed quantile neighborhood of either endpoint on which the function being differenced in the order-statistic formula is increasing, for all large $`n`$. For $`h>0`$ subtract one from the density ratio and divide by $`h`$, and for $`h=0`$ use $`-I'`$. The expected increment there dominates an exponential of arbitrarily small rate by the [binomial lower bound](entropy-ranks.md#why-finite-trees-suffice), taking a small fixed subinterval of strict increase as close to the endpoint as necessary. Negative increments are confined to a fixed interior band in the derivative integral, where the integrand is uniformly bounded and the binomial kernel exponentially small at a fixed rate. This comparison is valid also for unbounded endpoint values, since the negative derivative part is compactly supported and the expected values at the order statistics are finite. Thus the finite-tree errors cannot affect the sign either.

For interior $`u`$ with $`L_b(Q_b(u))<0`$, (4) gives a strictly positive limit. The only remaining case is $`Q_b(u)=x_0`$ at a contact. For the local roots there define
```math
 D_n=\prod_{j'=1}^{m}\max(s,|x_n-z_{j'}(t)|),\qquad s=n^{-1/2}.
```
Each factor in $`L_a(x_n+s y)/D_n`$, apart from the unit, is affine in $`y`$ with the larger of the two coefficient moduli equal to one. By compactness take a further subsequence on which these factors converge. The limiting product times $`U(b,x_0)`$ is a nonzero real polynomial $`P(y)`$. Again the normalized curvatures on this neighborhood are bounded by $`C(1+|y|)^m`$, and $`D_n\ge s^m`$. So (4)–(5) and the nonpositive gap imply
```math
 \mathbb E P\left(\frac{\sqrt{u(1-u)}}{f_b(x_0)}Z\right)\ge0 .
```
A nonzero nonpositive polynomial would have strictly negative expectation. Thus $`P>0`$ throughout some closed interval of positive length, giving a positive-curvature interval of length at least $`c_1s`$ within $`O(s)`$ of $`x_n`$. This rules out $`\lambda=0`$. If $`0<\lambda<\Lambda`$, then $`w`$ and $`s`$ are comparable. Passing to a subsequence, the component containing that interval has $`d_i=d`$ and $`(x_n-l_i)/w`$ has a finite limit. Formula (6) now contradicts the nonpositive gap, since the expected polynomial there is strictly negative at every position. This proves the rank statement.

## Consequences for parameter bounds

By [deletion](rank-deletion.md#upper-bounds-for-the-first-failure), once a nonpositive gap occurs, one occurs at every larger size. Comparing sizes immediately below and above $`(\Lambda\pm \epsilon)/w^2`$ for $`0<\epsilon<\Lambda`$ gives the last limit in (1). The same reasoning works for strict drops.

Suppose $`b=b_{\rm first}>0`$ and take the failing side to the right. Let $`c_N`$ be the decreasing parameter bounds from the deletion test and $`b_n`$ the [finite-tree grid bounds](entropy-ranks.md#the-experiment). With $`\alpha=1/(2\beta)`$ and $`K=(\Lambda/c^2)^\alpha`$ we obtain
```math
 c_N-b\sim K N^{-\alpha},\qquad
 (K-o(1))n^{-\alpha}\le b_n-b\le (K+o(1))n^{-\alpha}+1/n .
```
Indeed for $`0<\epsilon<K`$ there are no failures of the size-$`N`$ test between $`b`$ and $`b+(K-\epsilon)N^{-\alpha}`$ for all sufficiently large $`N`$, by taking subsequences in the rank statement. At $`b+(K+\epsilon)N^{-\alpha}`$ it fails. For the grid, the [uniform exclusion of false decreases](entropy-ranks.md#why-finite-trees-suffice) handles all parameters at or below $`b`$. Round the upper test point up to the next grid point. Its scaled width squared times $`n`$ has lower limit strictly above $`\Lambda`$, possibly infinite, so it is detected. Let $`\epsilon`$ decrease to zero. No monotonicity in the parameter is needed.

For a transverse double contact with local expansion $`L_a(x)=D(a-b)-B(x-x_0)^2/2+o(|a-b|+|x-x_0|^2)`$, $`D,B>0`$, the width is asymptotic to $`\sqrt{8D/B}\sqrt{a-b}`$. If it is the sole contact, then $`\tau=1/4`$ in the width scale. The deletion threshold constant is $`K=B u_0(1-u_0)/(2D f_b(x_0)^2)`$ with $`u_0=F_b(x_0)`$, agreeing with the [local calculation](entropy-ranks.md#what-happens-at-the-candidate-threshold). The known contact at $`a_*`$ has this local form. The [global sign proof](critical-saddle.md) establishes uniqueness of this contact and hence $`\tau=1/4`$ here. Identifying $`b_{\rm first}=a_*`$ remains open.
