# The symmetric beta limit as the parameter tends to zero

**Research note · 8 December 2026.** This analytic argument awaits independent review. The order of limits matters. We take the split-tree path-length limit first, then send the beta parameter to zero.

Write $`v=1-u`$ and $`H(u)=-u\log u-v\log v`$. For $`0<a\le1`$ let $`P_a`$ denote the $`\operatorname{Beta}(a,a)`$ law, $`U\sim P_a`$, $`V=1-U`$ and $`\mu_a=\mathbb E H(U)`$. Rescale the centered [Broutin–Holmgren limit](https://arxiv.org/pdf/1102.2541#page=6) by setting $`Y_a=\mu_a X_a`$. Thus
```math
 Y_a\ \stackrel d=\ \mu_a-H(U)+U Y_a^{(1)}+V Y_a^{(2)}
```
with independent copies independent of the split. Positive rescaling preserves log-concavity and the number of peaks.

**Theorem.** As $`a\downarrow0`$, the variables $`Y_a`$ converge in distribution and in all moments to a centered law $`Y_0`$ with variance $`2\zeta(3)-\zeta(2)`$. Its moment generating function $`M`$ is entire and is characterized by $`M(0)=1`$, $`M'(0)=0`$ and
```math
 \lambda z M(z)+\int_0^1
 \left[e^{-z H(u)}M(zu)M(zv)-M(z)\right]\,\nu(du)=0,
 \qquad
 \nu(du)=\frac{du}{2uv},\quad \lambda=\zeta(2).
```
The limit is the terminal compensated entropy of the critical beta-splitting fragmentation, with the sign convention below. All the laws for $`0\le a\le1`$ have strictly positive real analytic densities $`f_a`$. For every integer $`j\ge0`$ and real $`R\ge0`$,
```math
 \lim_{a\downarrow0}\ \sup_{x\in\mathbb R}
 e^{R|x|}\left|f_a^{(j)}(x)-f_0^{(j)}(x)\right|=0 .
```
In particular any failure of log-concavity at the endpoint would persist throughout a whole interval of positive parameters adjacent to zero. Whether the endpoint itself is log-concave remains open here.

## The compensated split integral

Set $`\nu_a=P_a/a`$ for $`a>0`$ and $`\nu_0=\nu`$. The densities
```math
 \frac{d\nu_a}{du}=\frac{(uv)^{a-1}}{a B(a,a)}
 \longrightarrow \frac1{2uv}
```
are bounded by a common multiple of $`1/(uv)`$ since $`a B(a,a)\to2`$. Near zero, $`H(u)=O(u(1+|\log u|))`$, and the other endpoint is symmetric. Dominated convergence gives
```math
 \lambda_a=\frac{\mu_a}{a}\longrightarrow
 \int H\,d\nu=\int_0^1\frac{-\log u}{1-u}\,du=\lambda,\qquad
 \int(1-u^n-v^n)\,d\nu_a\longrightarrow
 \int_0^1\frac{1-u^{n-1}}{1-u}\,du=\mathcal H_{n-1},
```
where $`\mathcal H_k=\sum_{j=1}^k 1/j`$ and $`n\ge2`$. In particular $`q_a=\int 2uv\,d\nu_a=1/(1+2a)`$. The variance recursion gives
```math
 \operatorname{Var}(Y_a)=\frac{\operatorname{Var}(H(U))}{a q_a}
 \longrightarrow \int H^2\,d\nu=2\zeta(3)-\zeta(2)>0 .
```
For the last integral expand the square and use
$`\int_0^1 u\log^2 u/(1-u)\,du=2\zeta(3)-2`$ and
$`\int_0^1\log u\log(1-u)\,du=2-\zeta(2)`$, both by termwise integration.

### Uniform exponential moments

For each $`R>0`$ we claim that some finite $`D>0`$ gives
```math
 M_a(s)=\mathbb E e^{s Y_a}\le e^{Ds^2}
 \qquad (|s|\le R,\ 0<a\le1).
```
Consider the real function
```math
 Q_a(s,D)=\frac{\mathbb E\exp\{s(\mu_a-H(U))-2Ds^2UV\}-1}{a}.
```
Factoring out $`e^{s\mu_a}`$ shows that it extends continuously to
```math
 Q_0(s,D)=\lambda s+\int\left(e^{-sH-2Ds^2uv}-1\right)d\nu .
```
Indeed the integrand in parentheses is bounded by a constant times $`H+uv`$ on compact sets of $`(s,D)`$. Near zero, uniformly in $`0<a\le1`$ for fixed $`D`$,
```math
 Q_a(s,D)=s^2\left[\frac{\operatorname{Var}(H(U))}{2a}-D q_a\right]
 +O_D(|s|^3).
```
The bounded toll and $`UV`$ have absolute first moments of order $`O(a)`$, giving this uniform Taylor remainder. Since $`q_a\ge1/3`$, first choose $`D`$ large enough to make the bracket uniformly negative. This handles a neighborhood of zero. For each remaining $`(a,s)`$ the function decreases with $`D`$ to $`-1/a`$ for $`a>0`$ and to $`-\infty`$ for $`a=0`$ by the infinite mass of $`\nu`$. Compactness and monotonicity give one enlarged $`D`$ for which $`Q_a\le0`$ everywhere required.

Start the distributional recursion at zero. If the bound holds for the children, the next transform is bounded by $`e^{Ds^2}(1+aQ_a(s,D))`$. For fixed $`a>0`$ the iterates converge in law to $`Y_a`$ by the centered mean-square contraction with squared factor $`\mathbb E(U^2+V^2)<1`$. Passing to the limit gives the claim.

### Identification by moments

The variance bound gives tightness. Along any weakly convergent subsequence with $`a\downarrow0`$, the exponential bounds give locally uniform convergence of the entire transforms and all their derivatives, by uniform integrability and local boundedness. Subtract the unsplit term in the recursion to obtain
```math
 0=\frac{e^{z\mu_a}-1}{a}M_a(z)
 +e^{z\mu_a}\int
 \left[e^{-z H}M_a(zu)M_a(zv)-M_a(z)\right]\,d\nu_a .
```
On compact complex sets the bracket is uniformly $`O(H+uv)`$ by the derivative bounds and $`M_a(0)=1`$. This proves the claimed limit equation. Writing $`m_n=[z^n]M(z)`$ gives $`m_0=1`$, $`m_1=0`$ and
```math
 \mathcal H_{n-1}m_n=\lambda m_{n-1}
 +\int\sum_{\substack{i+j+k=n\\0\le i,j<n\\k\ge0}}
 \frac{(-H)^k}{k!}u^i v^j m_i m_j\,d\nu
 \qquad(n\ge2).
```
Every integral is finite since either $`k>0`$ or both $`i,j>0`$. The recurrence uniquely determines the entire transform, hence every subsequential limit is the same. The transforms also vary continuously at positive $`a`$ by the same subsequence argument applied to the original recursion, whose moment coefficients have nonzero denominators at orders $`n\ge2`$.

## A uniform Fourier bound despite rare balanced splits

Write $`M_0=M`$. For each $`R>0`$ there exist $`c,C>0`$ such that
```math
 |\phi_{a,r}(t)|\le C e^{-c|t|},\qquad
 \phi_{a,r}(t)=\frac{M_a(r+it)}{M_a(r)},\qquad
 0\le a\le1,\quad |r|\le R .
```
The tilted laws are nondegenerate. Their variances have a positive minimum by continuity on this compact parameter set, and their third absolute moments are uniformly bounded. Thus $`|\phi_{a,r}(t)|^2=1-\operatorname{Var}_{a,r}(Y_a)t^2+O(|t|^3)`$ uniformly at zero. Choose $`h>0`$ small, then $`0<A<1`$ and $`c>0`$ so that
$`F_{a,r}(t)=e^{ct}|\phi_{a,r}(t)|<A`$ on $`[h,4h]`$. We may decrease $`c`$ further.

For $`a>0`$ the tilted recursion gives
```math
 F_{a,r}(t)\le\int F_{a,ru}(tu)F_{a,rv}(tv)\,dP_{a,r}(u),\qquad
 \frac{dP_{a,r}}{dP_a}
 =e^{r(\mu_a-H)}\frac{M_a(ru)M_a(rv)}{M_a(r)}.
```
This is a probability reweighting bounded above and below by positive constants independent of $`a,r`$ by Jensen's inequality and the exponential moment bounds.

Fix $`a>0`$. At a first $`t>4h`$ where the maximum of $`F_{a,r}(t)`$ over $`|r|\le R`$ reaches $`A`$, the larger child argument lies in $`[h,t)`$. Put $`w=\min(u,v)`$. If $`tw\ge h`$ the smaller child contributes at most $`A`$ too. This event includes $`1/4\le u\le3/4`$, of tilted probability at least $`\delta a`$ for some uniform $`\delta>0`$, by the formula for $`\nu_a`$. Otherwise the smaller child contributes at most $`e^{ctw}\le1+c e^{ch}tw`$. The possible excess is controlled by
```math
 t\int_{tw<h}w\,dP_{a,r}\le C_1 a t\int_0^{h/t}\frac{u}{u(1-u)}\,du
 \le C_2 a h .
```
After dividing by $`A`$ the right side of the recursion is at most
$`1-\delta a(1-A)+C_2 c e^{ch}a h<1`$ for sufficiently small $`c`$. This rules out first contact. Conjugation covers negative $`t`$, and convergence of the transforms gives the same bound at $`a=0`$.

Fourier inversion now gives analytic densities in a common strip about the real axis. For $`r=\pm R`$, invert $`M_a(r+it)`$ to get $`e^{rx}f_a(x)`$. The exponential bound allows arbitrary differentiations and dominated convergence in these inversions, uniformly in real $`x`$. Applying $`(\partial_x-r)^j`$ to the tilted densities proves the stated weighted convergence and gives uniform bounds on $`e^{R|x|}|f_a^{(j)}(x)|`$.

### Strict positivity at the endpoint

The nonnegative analytic density $`f_0`$ is positive almost everywhere. Let $`g_u`$ be the density of $`uY_0^{(1)}+vY_0^{(2)}-H(u)`$. For $`0<u\le1/2`$,
```math
 g_u(x)=\frac1v\,\mathbb E f_0\left(\frac{x+H(u)-uY_0}{v}\right).
```
Every $`g_u`$ for $`0<u<1`$ is strictly positive everywhere by convolution. Moreover
$`\|g_u-f_0\|_1+\|g_u-f_0\|_\infty\le C(H(u)+u)`$ on the half-interval. Indeed translations cost at most their absolute size times the corresponding norm of the derivative, and differentiating $`v^{-1} f_0(x/v)`$ in $`v\in[1/2,1]`$ uses only the norms of $`f_0`$ and $`x f_0'`$. These norms are finite by the tilted bounds. Use symmetry on the other half.

The compensated integral of the density differences is therefore continuous and integrable. With the Fourier convention $`\widehat f(t)=\int e^{itx}f(x)\,dx`$, the limit equation at $`z=it`$ gives
```math
 \lambda f_0'(x)=\int(g_u(x)-f_0(x))\,d\nu(u).
```
At a zero of $`f_0`$ the left side vanishes and the right side is strictly positive, a contradiction. For $`a>0`$ the same convolution positivity applies directly in the split recursion, using the additional translation by $`\mu_a`$. Thus on each compact spatial interval the densities are bounded away from zero uniformly over $`0\le a\le1`$ by joint continuity.

## Identification with critical beta-splitting

In the conservative homogeneous binary fragmentation with dislocation measure $`\nu_a`$, start with a unit mass. Write $`p_i(t)`$ for the fragment masses and put
```math
 S_a(t)=-\sum_i p_i(t)\log p_i(t),\qquad
 D_a(t)=\lambda_a t-S_a(t),\qquad \lambda_0=\lambda .
```
Here a dislocation at $`u`$ replaces a mass $`p`$ by $`pu,pv`$. At zero, folding the measure onto the larger child gives $`du/(u(1-u))`$ on $`[1/2,1)`$. This is precisely the critical model of [Aldous and Janson, Sections 4.1–4.5, especially (4.12)](https://arxiv.org/pdf/2412.09655#page=17). For positive $`a`$ the folded measure is proportional to the beta-splitting measure of [Chorbadzhiyska, Minchev and Savov, Section 3.1](https://arxiv.org/pdf/2608.18320#page=11), with their parameter $`\beta=a-1`$ and a deterministic change of clock.

**Claim.** The martingale $`D_0(t)`$ converges in mean square as $`t\to\infty`$ and
```math
 D_0(\infty)\ \stackrel d=\ Y_0 .
```
The martingale itself has a standard origin. It is the derivative at $`b=0`$ of the additive martingale
```math
 e^{t\Phi_a(b)}\sum_i p_i(t)^{1+b},\qquad
 \Phi_a(b)=\int(1-u^{1+b}-v^{1+b})\,d\nu_a,
```
since $`\Phi_a'(0)=\lambda_a`$. See [Bertoin and Rouault, Proposition 1 and Theorem 3](https://arxiv.org/pdf/math/0409545#page=5) for the additive family. The right derivative of the sum follows from monotone convergence once the entropy is finite. We prove the terminal-law identification directly.

For $`a>0`$ each mass splits independently at rate $`1/a`$ with split law $`P_a`$. A split adds $`p H(u)`$ to the entropy, so its total conditional drift is $`\lambda_a`$ per unit time since the masses sum to one. Thus $`D_a`$ is a compensated jump martingale. A split also reduces the sum of squared masses by $`2uvp^2`$, giving $`\mathbb E\sum_i p_i(t)^2=e^{-q_a t}`$. Consequently, with $`K_a=\int H^2\,d\nu_a`$,
```math
 \mathbb E D_a(t)^2=K_a\int_0^t e^{-q_a s}\,ds,\qquad
 \mathbb E|D_a(\infty)-D_a(t)|^2=\frac{K_a}{q_a}e^{-q_a t}.
```
Indeed the conditional rate of the sum of squared jumps is $`K_a\sum_i p_i^2\le K_a`$, justifying square integrability and the martingale isometry. The terminal variables exist in mean square and the last bound tends to zero uniformly in $`0<a\le1`$.

The first lifetime is $`aE`$ for a unit exponential $`E`$ independent of the split. The branching property thus gives the same centered recursion for $`D_a(\infty)`$ as for $`Y_a`$, with toll $`\mu_a E-H(U)`$. Couple the recursions on a common binary tree with independent lifetime marks. The depth-truncated sums converge in mean square because the centered level increments are orthogonal and their variances decrease geometrically with ratio $`\mathbb E(U^2+V^2)`$. Their difference has toll $`\mu_a(E-1)`$, whence
```math
 \mathbb E|D_a(\infty)-Y_a|^2
 =\frac{\mu_a^2}{1-\mathbb E(U^2+V^2)}
 =\frac{\mu_a^2}{a q_a}=O(a)
```
in this coupling. In particular $`D_a(\infty)`$ converges in law to $`Y_0`$.

To pass to the critical fragmentation at fixed time, sample finitely many independent uniform labels from the mass partition. For any specified division of a block of $`m`$ labels into two nonempty sets of sizes $`j,m-j`$, its split rate is
```math
 \int\left(u^jv^{m-j}+v^j u^{m-j}\right)\,d\nu_a .
```
These rates converge to the critical rates by domination. Thus the finite-state generators and their transition matrices converge. In particular all finite collections of power sums $`\sum_i p_i(t)^k`$ for integer $`k\ge2`$ converge jointly in distribution. Their mixed moments are probabilities of agreement within respective disjoint groups of sampled labels, and the power sums take values in $`[0,1]`$.

The critical entropy has expectation $`\lambda t`$. Indeed it is the conditional mean of minus the log mass of a uniform tag given the masses. By [Aldous and Janson, Theorem 4.5](https://arxiv.org/pdf/2412.09655#page=18) the Laplace transform of this tagged log loss is $`\exp\{-t(\psi(1+b)-\psi(1))\}`$ at argument $`b\ge0`$, where $`\psi`$ is the digamma function. Differentiation at zero gives the assertion. The fragmentation property now makes $`D_0`$ a martingale, since conditional expected entropy increments equal $`\lambda`$ times elapsed time.

Approximate each entropy from below by
```math
 S_{a,L}(t)=\sum_i p_i(t)\sum_{j=1}^L\frac{(1-p_i(t))^j}{j}.
```
This bounded polynomial in the power sums, including $`\sum_i p_i(t)=1`$, converges in law and mean for fixed $`L,t`$ as $`a\downarrow0`$. The full expectations converge too, since $`\lambda_a t\to\lambda t`$. Thus
$`\lim_{L\to\infty}\limsup_{a\downarrow0}\mathbb E[S_a(t)-S_{a,L}(t)]=0`$ by monotone convergence at zero. This proves $`D_a(t)\Rightarrow D_0(t)`$ for fixed $`t`$.

Lower semicontinuity of the second moment gives $`\sup_t\mathbb E D_0(t)^2\le K_0`$ using $`q_0=1`$. Hence $`D_0`$ has a mean-square limit. Testing against bounded Lipschitz functions, the uniform terminal bound for $`a>0`$ allows $`t\to\infty`$ after the fixed-time convergence. This identifies $`D_0(\infty)`$ with $`Y_0`$ in law, as claimed.

## Consequences for shape

* If the densities are log-concave along any sequence $`a\downarrow0`$, the endpoint density is log-concave by pointwise convergence. It then satisfies the strict chord inequality at distinct points, since an affine segment of its analytic logarithm would force an exponential density on the whole line.
* If log-concavity fails at zero, some point has $`(\log f_0)''>0`$. The violation persists for every sufficiently small positive $`a`$. Equivalently, one fixed polynomial in the [moment criterion](beta-matrix.md#a-one-variable-criterion) witnesses failure for all such parameters by moment convergence.
* Strictly negative logarithmic curvature on a compact interval at zero persists on that interval. The separate [left](beta-left-zero.md) and [right](beta-right-curvature.md) estimates give strict signs beyond common cutoffs in this scaling. Every finite collection of distinct peaks at the endpoint likewise persists in disjoint neighborhoods, by strict local maximality and uniform convergence.

The identification concerns an iterated limit of split-tree laws. It supplies no interchange with a joint limit in the tree size and split parameter, and no claim about the centering and scaling of path length in a finite critical tree.
