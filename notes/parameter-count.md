# Finitely many changes of log-concavity away from the zero parameter

**Research note · 8 December 2026.** Proposed proof awaiting independent review. The [entropy rank test](entropy-ranks.md) converges to the first failure of log-concavity. We prove an algebraic convergence rate if the first failure parameter is positive. We do not identify it with the [local threshold](beta-transition.md).

Write $`X_a`$ for the centered binary split-tree limit with symmetric $`\operatorname{Beta}(a,a)`$ split, $`Y_a=\mu_a X_a`$ and $`\mu_a=\mathbb E H(U)`$, where $`H(u)=-u\log u-(1-u)\log(1-u)`$. Put
```math
 \mathcal E=\{a>0:\text{the density of } X_a\text{ is not log-concave}\},\qquad
 b_{\rm first}=\inf\mathcal E .
```

**Theorem.** On every compact interval in $`(0,\infty)`$, the failure set $`\mathcal E`$ is a finite union of relatively open intervals. The number of components of the positive log-curvature region in the spatial variable, as well as the number of density peaks, is finite and piecewise constant in the parameter on a finite partition into intervals and points. Thus any infinite sequence of distinct parameter transitions for log-concavity would have to accumulate at zero, since all parameters above the certified local threshold fail.

If $`b_{\rm first}>0`$ then some open interval immediately to its right consists entirely of failures. Moreover the [first decreasing-rank grid point](entropy-ranks.md#the-experiment) $`b_n`$ satisfies, for some integer $`m\ge1`$ and finite constant $`C`$,
```math
 0\le b_n-b_{\rm first}\le C n^{-1/m}
 \qquad\text{for all sufficiently large }n .
```
This does not assume a transverse first contact or a single transition. Neither the number of intervals nor the exponent in this estimate is explicit.

The [local branch analysis](transition-branches.md) sharpens the conditional rate. The [total rank decrease](transition-singularities.md) detects the boundary of the log-concave component containing 1, and [smoothness at zero](smooth-zero.md) restricts any accumulation there.

## Complexification of the split parameter

The useful normalization for this step is $`X_a`$ itself. Its toll $`1-H/\mu_a`$ has a constant term independent of the parameter. At a complex parameter the growth of its Fourier multiplier can therefore be bounded by a multiple of the split entropy in the exponent. This matters for splits arbitrarily close to the endpoints.

Fix an arbitrary compact real interval $`K\subset(0,\infty)`$ and work on a slightly larger compact positive interval $`I`$ containing $`K`$ in its interior. Write $`v=1-u`$, $`z=p+iy`$ and
```math
 dP_z(u)=\frac{(uv)^{z-1}}{\mathrm B(z,z)}\,du,\qquad
 \mu_z=\int H\,dP_z,\qquad C_z(u)=1-H(u)/\mu_z .
```
For $`p\in I`$ and sufficiently small $`|y|`$ the beta integral and $`\mu_z`$ are holomorphic and nonzero on a neighborhood of the strip segment, by compactness and positivity at real parameters. With fixed constants $`C_0,C_1`$ we have
```math
 |dP_z|\le(1+C_0|y|)\,dP_p,\qquad
 |e^{itC_z(u)}|\le e^{C_1 |y|\,|t| H(u)}
 \quad(t\in\mathbb R).
 \tag{1}
```
Indeed the modulus of the beta density ratio is $`\mathrm B(p,p)/|\mathrm B(z,z)|`$ and the imaginary part of $`1/\mu_z`$ is $`O(|y|)`$. The complex integrals satisfy $`\int dP_z=1`$ and $`\int C_z\,dP_z=0`$.

For real $`t`$ iterate from $`\phi^{[0]}_z(t)=1`$ by
```math
 \phi^{[d+1]}_z(t)=
 \int_0^1 e^{itC_z(u)}\phi^{[d]}_z(tu)\phi^{[d]}_z(tv)\,dP_z(u).
 \tag{2}
```
All finite iterates are jointly continuous in $`(z,t)`$ and holomorphic in $`z`$ by dominated integration on compact subsets. For real $`z=p`$ they converge to the characteristic function of $`X_p`$ by the centered mean-square contraction, uniformly in $`p\in I`$ and bounded $`t`$. Indeed the squared contraction factor $`\int(u^2+v^2)\,dP_p`$ is uniformly below one and the variances are bounded.

**A first bound.** There exist $`M,h>0`$ such that, after narrowing the strip,
```math
 |\phi^{[d]}_z(t)-1|\le M t^2\qquad(|t|\le h,\ d\ge0).
```
To see this, the centered phase alone gives $`|\int(e^{itC_z}-1)\,dP_z|\le C_2 t^2`$ for $`|t|\le1`$ by the bounded toll and Taylor's theorem. Choose the strip width $`\delta`$ and an initial $`h\le1`$ so that
```math
 q=(1+C_0\delta)e^{C_1\delta h\log2}
 \sup_{p\in I}\int(u^2+v^2)\,dP_p<1.
```
Under the inductive bound the remaining terms divided by $`t^2`$ cost at most $`qM+C_3M^2 h^2`$ with $`C_3`$ independent of further reductions of $`h`$. Choose $`M`$ so $`C_2+qM<M`$ and decrease $`h`$ for the final term.

For $`r=|t|`$ put
```math
 L(r)=r\log(1+r),\qquad
 \Delta(r,u)=L(r)-L(ru)-L(rv).
```
Then $`\Delta(r,u)>0`$ for $`r>0`$ and $`0<u<1`$, and it increases with $`r`$ since $`L'`$ is strictly increasing. Also
```math
 \Delta(r,u)\ge r H(u)-2
```
by $`0\le L(r)-r\log r\le1`$. We claim $`|\phi^{[d]}_z(t)|\le e^{D L(r)}`$ for all $`r,d`$ with a finite constant $`D`$. For $`r\le h`$ choose $`D`$ using the small-frequency bound and $`L(r)\ge r^2/(1+h)`$. For $`r\ge h`$ the ratio in the induction step of (2) is bounded by
```math
 (1+C_0\delta)e^{2C_1\delta}
 \int e^{-(D-C_1\delta)\Delta(h,u)}\,dP_p(u).
```
As $`D\to\infty`$ this tends uniformly to zero by a common integrable beta envelope and positivity of $`\Delta(h,u)`$. This proves the claim.

Normal families and uniqueness on the real interval now give a holomorphic limit $`\phi_z(t)`$ for each fixed $`t`$ in the open rectangle $`p\in\operatorname{int} I,\ |y|<\delta`$. The limit is jointly continuous there. Indeed for any convergent sequence of real frequencies the functions of $`z`$ are locally bounded by the first bound and converge on the real interval to the correct limit, so they converge locally uniformly by the same normal-family argument. Dominated convergence in (2) gives the fixed-point equation at complex parameters.

## A shrinking complex neighborhood with Fourier decay

Pass to an intermediate compact interval $`I'`$ with $`K\subset\operatorname{int} I'\subset I'\subset\operatorname{int} I`$. There exist $`b,\delta_1,C>0`$ such that
```math
 |\phi_z(t)|\le C\exp\{-b|t|+C_1|y|L(|t|)\},
 \qquad p\in I',\quad |y|\le\delta_1 .
 \tag{3}
```
Here is the uniform contraction. Write $`F_z(t)=e^{br-C_1|y|L(r)}|\phi_z(t)|`$. On $`h\le r\le4h`$ the real characteristic functions have modulus uniformly less than one by continuity and [existence of densities](split-shape.md). Choose $`0<A<1`$ strictly above this real supremum. For all sufficiently small $`b,\delta_1`$ we have $`F_z<A`$ there. For $`r\le h`$ we have $`F_z\le1+\epsilon`$ with any prescribed $`\epsilon>0`$ by real modulus at most one, compactness and further reduction of $`b,\delta_1`$.

At a first later contact with $`A`$ along either sign of $`t`$ for a fixed $`z`$, the larger child has absolute frequency in $`[h,r)`$ and contributes at most $`A`$. Both children do so on $`1/4\le u\le3/4`$, of $`P_p`$-probability at least $`\eta>0`$ uniformly. By (1), (2) and the inequality for $`\Delta`$, the right side after division by $`A`$ is at most
```math
 (1+C_0\delta_1)e^{2C_1\delta_1}
 \left[\eta A+(1-\eta)(1+\epsilon)\right].
```
Choose $`\epsilon`$ and then $`\delta_1,b`$ small so this is below one. This excludes contact and proves (3).

There is thus $`\gamma>0`$ such that on each circle centered at a real $`a`$ in a fixed open neighborhood of $`K`$ of radius $`\gamma/\log(e+|t|)`$ the bound in (3) is at most $`C e^{-b|t|/2}`$. Cauchy's estimate gives
```math
 |\partial_a^k\phi_a(t)|
 \le C\,k!\,\gamma^{-k}\log(e+|t|)^k e^{-b|t|/2}.
 \tag{4}
```

## Quasianalyticity and the number of transitions

Let $`f(a,x)`$ be the density of $`X_a`$. Fourier inversion with (4) permits all mixed derivatives. For $`n=j+k`$ there is a constant $`A_0`$ independent of $`n,x`$ such that
```math
 |\partial_x^j\partial_a^k f(a,x)|
 \le A_0^{n+1}\,n!\,[\log(e+n)]^n.
 \tag{5}
```
Indeed put $`c=b/2`$ and choose $`D_0\ge2/c`$. Concavity of $`\log\log(e+r)`$ in $`r\ge0`$ and its tangent at $`D_0 n`$ give
```math
 [\log(e+r)]^k\le [\log(e+D_0 n)]^k e^{cr/2}.
```
Integrate $`r^j e^{-cr/2}`$ over the positive half-line, use $`k!j!\le n!`$ and absorb the fixed ratio between the logarithms into the constant. The estimates hold on an open neighborhood of each compact parameter-position box.

We use [J.-P. Rolin, P. Speissegger and A. J. Wilkie, *Quasianalytic Denjoy-Carleman classes and o-minimality*, J. Amer. Math. Soc. **16** (2003), 751–777, Theorem 1, pp. 751–752](https://doi.org/10.1090/S0894-0347-03-00427-2). In their convention the sequence in (DC) **includes** the factorial. Their class $`C_B^0(M)`$ on a compact box consists of restrictions having a smooth extension to a neighborhood with all derivatives of total order $`n`$ bounded by $`A^{n+1}M_n`$ there. Their $`C_B(M)`$ also admits shifts $`(M_{n+j})_{n\ge0}`$ for fixed nonnegative $`j`$. The theorem gives o-minimality and polynomial boundedness for the real field enlarged by these functions restricted to closed unit boxes and set to zero outside, provided $`(M_n/n!)`$ is log-convex and $`\sum_{n\ge0} M_n/M_{n+1}=\infty`$.

Take $`M_n=n![\log(e+n)]^n`$. The function $`x\log\log(e+x)`$ is convex for $`x\ge0`$ since its second derivative has the sign of $`(x+2e)\log(e+x)-x`$. Also $`M_n/M_{n+1}\sim 1/(n\log n)`$. Thus both hypotheses hold. By (5), after affine rescaling of the boxes, the restrictions of $`f`$ and of every fixed derivative are definable in this one structure. We use real constants as parameters.

The [left](beta-left-curvature.md) and [right](beta-right-curvature.md) tail theorems give a common compact interval $`[-R,R]`$ containing every point of nonnegative log curvature for $`a\in K`$. The scaling from $`Y_a`$ to $`X_a`$ is bounded above and below on $`K`$. On this box the failure region
```math
 \{(a,x): f f_{xx}-f_x^2>0\}
```
is definable, and so is its projection to $`a`$. An o-minimal subset of the line is a finite union of points and intervals. Continuity makes this projection relatively open in $`K`$, proving the first assertion. Cell decomposition also makes the number of components in each spatial fiber constant on finitely many parameter intervals and points. The same applies to the peaks, defined by strict local maximality. To bound their positions, the scores eventually have the signs of the inward directions by tail concavity and integrability. Choose one sufficiently distant position on each side at each parameter where these signs are strict. Joint continuity and a finite cover of $`K`$, together with tail monotonicity, give common positions. On the resulting compact box analyticity in $`x`$ excludes any accumulation of stationary points for fixed $`a`$.

The positive log-curvature integral in [the rank test](entropy-ranks.md#how-much-does-the-rank-sequence-decrease) is likewise definable on $`K`$. For $`X_a`$ sum the differences of $`f_x/f`$ across the endpoints of the finitely many intervals in each positive-curvature fiber, using cell decomposition. For the reflected entropy variable $`-Y_a`$ divide the sum by $`\mu_a`$, a positive restricted analytic function on $`K`$. This avoids any assumption of definability under general integration.

## An algebraic convergence rate for the first rank decrease

Suppose $`b=b_{\rm first}>0`$. We know $`b<13`$ from the certified failures. The set $`\mathcal E`$ is open, and the finiteness just proved on a neighborhood of $`b`$ implies $`(b,b+\delta)\subset\mathcal E`$ for some $`\delta>0`$. On this neighborhood write
```math
 J(a)=\max_{|x|\le R}\frac{f f_{xx}-f_x^2}{f^2}(a,x).
```
This is definable by the characterization of a maximum using quantifiers. It is positive for $`b<a<b+\delta`$. By polynomial boundedness applied to $`1/J(b+1/t)`$ for large positive $`t`$, extended by zero elsewhere, there exist $`c_0>0`$ and an integer $`m\ge1`$ such that
```math
 J(a)\ge c_0(a-b)^m\qquad(b<a<b+\delta')
```
for some $`\delta'>0`$.

Use the reflected entropy variable $`-Y_a`$ for the rank law. Write $`g_a,F_a,Q_a`$ for its density, distribution function and quantile, and
```math
 G_a(u)=-\frac{(\log g_a)''(Q_a(u))}{g_a(Q_a(u))}.
```
The maximizing positions for $`J`$ become $`-\mu_a x`$ in this scale. Their quantiles lie in a fixed closed interior band because the positions stay bounded and the densities are jointly continuous and positive. At such a quantile $`u_a`$ we have $`G_a(u_a)\le-c_1(a-b)^m`$ since the transformed log curvature is $`J(a)/\mu_a^2`$ and the densities are uniformly bounded.

Uniformly on a slightly larger closed interior band the rank formula gives
```math
 n^3\big(p_{n,j+1}(a)-p_{n,j}(a)\big)
 =G_a(j/n)+O(1/n).
```
For clarity, the adjacent-rank integral for the limiting law uses $`B\sim\operatorname{Beta}(j+2,n-j+1)`$ and the expectation of $`\rho'_{1/n}(B)`$ divided by $`(n+1)(n+2)`$, with $`\rho_h(u)=g_a(Q_a(u)-h)/g_a(Q_a(u))`$ smoothly cut off beyond a larger interior band. The cutoff costs exponentially little in the original rank probabilities by binomial concentration and $`\int\rho_h=1`$. On the band $`\rho'_{1/n}=G_a/n+O(n^{-2})`$ uniformly. Also $`\mathbb E B=j/n+O(1/n)`$ and $`\operatorname{Var}(B)=O(1/n)`$. The uniform second derivative bound on $`G_a`$ on enlarged bands gives the formula by Taylor's theorem. The finite-tree coupling in [the counting argument](entropy-ranks.md#why-finite-trees-suffice) adds only an exponentially small error here.

Take the first grid point at or above $`b+D n^{-1/m}`$ for a sufficiently large fixed $`D`$, and the nearest rank to $`n u_a`$. Rounding the quantile changes $`G_a`$ by $`O(1/n)`$, so the displayed gap is strictly negative for large $`n`$ by the lower bound on $`J`$. The counting theorem excludes false decreases at any log-concave grid point for all sufficiently large $`n`$. This proves the claimed two-sided bound.

The holomorphic argument used a compact interval bounded away from zero. Neither a positive lower bound for $`b_{\rm first}`$ nor the absence of additional failure intervals below the known transition follows from it.
