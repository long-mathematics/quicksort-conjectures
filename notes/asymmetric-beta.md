# Both tails and global log-concavity for asymmetric beta splits

Let $`U\sim{\rm Beta}(a,b)`$, $`H=-U\log U-(1-U)\log(1-U)`$, $`\mu=\mathbb EH`$, and let $`X`$ be the centered split-tree path-length limit with toll $`1-H/\mu`$. Write $`Y=\mu X`$, $`M(z)=\mathbb E e^{zY}`$, $`K=\log M`$ on the real line, and $`f_X,f_Y`$ for the densities. The children are independent copies independent of the split. The two children may be randomly permuted in the tree model. [Broutin and Holmgren, Theorem 2.1](https://arxiv.org/pdf/1102.2541#page=6)

**Theorem.** Uniformly on each compact subset of $`(0,\infty)^2`$,
```math
 -(\log f_X)''(x)\sim \frac{\min(a,b)}{x}\qquad (x\to+\infty).
```
Together with the [uniform Dirichlet left-tail theorem](beta-left-curvature.md), this confines every possible point of nonnegative log curvature to one bounded spatial interval on every such compact parameter set. The parameters with everywhere strictly negative curvature form an **open set in the plane**. The parameters with some positive curvature also form an open set. Both assertions follow by joint continuity of the first two spatial derivatives and positivity of the densities, using compactness in space for the first. Uniform Fourier decay on compact real tilts and joint continuity are established by the [compact Dirichlet estimates](beta-left-curvature.md#1-real-estimates-and-uniformity).

There are open neighborhoods of $`(1,1),(2,2),(1,2),(2,1),(2,3),(3,2)`$ with everywhere negative curvature. For each $`a>a_*`$ there are open neighborhoods of $`(a,a),(a,a+1),(a+1,a)`$ with a point of positive curvature. Here $`a_*`$ is the [certified local transition](beta-transition.md). The exact identities giving the off-diagonal points are proved next. The size and connectivity of these open neighborhoods are unresolved.

On the [line with one parameter fixed at one](beta-one-line.md), the limit as the other parameter tends to zero agrees in entropy units with the symmetric critical beta-splitting law. As the other parameter increases to infinity, the centered path length divided by the square root of half that parameter converges to a standard Gaussian. Global log-concavity along the whole line remains open.

There is also an exact test at an arbitrary positive pair $`(a,b)`$. Write $`Q=P^2`$ for the square of a real polynomial. The density is log-concave if and only if, for every such polynomial,
```math
 \mathbb E[Q(X)]\,\mathbb E[Q(X)+XQ'(X)]
 \ \ge\ \mathbb E[XQ(X)]\,\mathbb E[Q'(X)] .
```
The [covariance proof](beta-matrix.md#a-one-variable-criterion) applies because the density is positive and its derivatives decay exponentially. Each side can be computed by differentiating the beta integral and applying the [split moment recurrence](peak-criteria.md#compute-the-moments-once). Failure therefore always has a witness of finite degree. The local graphs and explicit parameter bands below give regions identifiable directly from $`(a,b)`$.

## Exact matches between split laws

The unordered split with parameters $`(a,a+1)`$ has the same law as the split with parameters $`(a,a)`$, since the two oriented beta densities relative to the symmetric beta density are $`2u`$ and $`2(1-u)`$. Their mean is identically one. Consequently the entire centered path-length distributions and their normalizations coincide. This transfers the [ordinary Quicksort proof](../papers/shape/main.tex) to $`(1,2)`$ and the [median-of-three proof](../research/limiting-densities/median-of-three/beta2-global-proof.pdf) to $`(2,3)`$. The same identity transfers all known symmetric failures, their spatial witnesses and the contact at $`a_*`$.

In fact this gives all coincidences of unordered beta split laws up to exchanging parameters. With $`m=\min(a,b)`$, $`\delta=|a-b|`$, the symmetrized density is proportional to
```math
 [u(1-u)]^{m-1}\big(u^\delta+(1-u)^\delta\big).
```
The endpoint exponent determines $`m`$. The ratio of the parenthetical factor at the midpoint to its endpoint limit is $`2^{1-\delta}`$ for $`\delta>0`$, and is 1 for $`\delta=0`$. The only ambiguity is $`\delta=0`$ versus $`\delta=1`$, for which the factors are constant. This classification concerns the split law.

The **centered path-length law itself determines the unordered split law** within this family. Write $`K_X(t)=\log\mathbb E e^{tX}`$. The mean estimate below and $`K_X(t)=K(t/\mu)`$ give the two invariants
```math
 m^{-1}=\lim_{t\to\infty}t^{-1}\log K_X'(t),\qquad
 P=\lim_{t\to\infty}t e^{-t/m}K_X'(t).
```
For fixed unequal parameters the term of smaller shape dominates the equation for $`\lambda`$ below. Thus $`P^m=\Gamma(m+k)/\Gamma(k)`$ for $`k=\max(a,b)>m`$. For equal parameters $`P^m=2\Gamma(2m)/\Gamma(m)`$. The first expression strictly increases in $`k`$ since the digamma function increases. At $`k=m+1`$ it equals the diagonal value by the gamma recurrence. Hence two parameter pairs give the same centered path-length law precisely when they give the same unordered split law.

## Finite local structure of the failure set

On each compact rectangle $`J\subset(0,\infty)^2`$, the parameters can be partitioned into finitely many cells on each of which the number of strict density peaks and the number of intervals of positive log curvature are constant. In particular the global failure region and its boundary relative to $`J`$ have finitely many connected components on $`J`$.

Here are the details needed to extend the [one-parameter proof](parameter-count.md). For jointly complex parameters $`\zeta=(a+i u,b+i v)`$, put $`\epsilon=\max(|u|,|v|)`$. On a small complex neighborhood of a slightly larger positive rectangle the ratio of the modulus of the complex beta density to the real beta density is exactly $`\mathrm B(a,b)/|\mathrm B(\zeta_1,\zeta_2)|\le1+C\epsilon`$, and $`|\Im(1/\mu_\zeta)|\le C\epsilon`$ by holomorphy and positivity on the real rectangle. Thus the modulus of the Fourier toll multiplier for the original $`X`$ is at most $`e^{C\epsilon |t| H}`$. The [centered small-frequency induction and frequency majorant](parameter-count.md#complexification-of-the-split-parameter) use just these two bounds, the uniform contraction $`\mathbb E(U^2+(1-U)^2)<1`$ with a strict margin, and an integrable common beta envelope. They apply without change to the two coordinates. The finite-tree transforms are jointly holomorphic by dominated integration. Uniqueness of the normal-family limit from the real rectangle follows by applying the one-variable identity theorem successively in each coordinate.

The [shrinking-neighborhood bound](parameter-count.md#a-shrinking-complex-neighborhood-with-fourier-decay) also uses only the same estimates and a uniform positive probability of $`1/4\le U\le3/4`$. Hence $`|\phi_\zeta(t)|\le C e^{-c|t|}`$ throughout complex polydisks of radius $`\gamma/\log(e+|t|)`$ centered in a neighborhood of $`J`$. For multi-index $`\alpha`$ in the two parameters, Cauchy's inequalities give
```math
 |\partial_{a,b}^\alpha\phi(t)|\le C\alpha!\,\gamma^{-|\alpha|}
       [\log(e+|t|)]^{|\alpha|} e^{-c|t|/2}.
```
The [mixed derivative estimate](parameter-count.md#quasianalyticity-and-the-number-of-transitions) after Fourier inversion is therefore $`C^{n+1}n![\log(e+n)]^n`$ for total order $`n`$ in position and both parameters. This proves joint smoothness. It also puts the restricted density and its fixed derivatives in the o-minimal structure of [Rolin, Speissegger and Wilkie, Theorem 1](https://doi.org/10.1090/S0894-0347-03-00427-2). The two tail theorems give a common compact spatial box containing all curvature zeros. Enlarging it encloses all peaks too. Indeed at each parameter the decreasing scores in the two tails eventually have the inward signs by integrability. Continuity, a finite cover and tail monotonicity make these thresholds uniform. Cell decomposition applied to the definable sets of strict local maxima and of positive curvature gives the assertion. Spatial analyticity excludes intervals of stationary points.

## A local boundary at the symmetric contact

Put $`p=(a+b)/2`$, $`\delta=(a-b)/2`$ in this section only, and use the density $`f`$ of $`48Y`$ and $`D=\pi^2(ff_{xx}-f_x^2)`$ in the [transition normalization](beta-transition.md). The preceding smoothness persists after this smooth parameter-dependent scaling. Near $`(p,\delta)=(a_*,0)`$ there is a smooth even function $`p_c(\delta)`$ with $`p_c(0)=a_*`$. Within the original contact window, the density is log-concave precisely for $`p\le p_c(\delta)`$. There is also such a graph near each of the two shifted points $`(a,b)=(a_*,a_*+1),(a_*+1,a_*)`$. These two graphs are exchanged by $`\delta\mapsto-\delta`$.

Indeed at each base contact $`D=D_x=0`$, $`D_{xx}<0`$, $`D_p>0`$. On the diagonal these facts are the [certified contact estimates](beta-transition.md#1-reduction-to-bounds-on-a-rectangle). On the two shifted lines, varying $`p`$ along the line varies the corresponding symmetric parameter at unit speed. The implicit function theorem first gives the unique local maximizer $`x(p,\delta)`$ from $`D_x=0`$. Compactness of the remaining part of the contact window keeps its curvature strictly negative. The maximum value increases strictly with $`p`$ because its $`p`$ derivative there is $`D_p>0`$. A second application of the implicit function theorem gives the graph and its orientation. At the diagonal contact symmetry gives $`p_c'(0)=0`$ and $`p_c''(0)=-D_{\delta\delta}/D_p`$ there.

The split-law perturbation entering the diagonal second derivative has an explicit score. If $`L(u)=\log(u/(1-u))`$, the folded split law at $`(p,\delta)`$ has density relative to the symmetric folded law at $`(p,0)`$ equal to
```math
 \frac{\cosh(\delta L(u))}{\mathbb E_{p,0}\cosh(\delta L(U))}.
```
This follows by averaging the two oriented beta densities. Thus the second imbalance derivative of the expectation of any bounded symmetric split function $`F`$ at $`\delta=0`$ is $`\mathrm{Cov}_{p,0}(F,L^2)`$. At $`\delta=\pm1/2`$ its first derivative is $`\pm\mathrm{Cov}_{p,\delta}(F,(2U-1)L)`$. The latter follows from $`\tanh(L/2)=2U-1`$. These identities specify the perturbations of the split law and of $`\mu`$ in the density recursion. The signs of $`p_c''(0)`$ and of the slopes of the two translated graphs remain undetermined here.

The [global tilted-inversion certificate](critical-saddle.md) gives strictly negative log curvature away from the single contact at $`a_*`$. Thus each of these three graphs gives a **global** classification for parameters in a neighborhood of its base point. The two uniform tail estimates and compactness keep the curvature strictly negative outside the contact window at all nearby parameters. For $`p<p_c(\delta)`$ it is strictly negative everywhere, and for equality it has a unique zero. For $`p>p_c(\delta)`$ there is exactly one interval of positive curvature, with two simple zeros as endpoints. This follows from $`D_{xx}<0`$ on the contact window and negative endpoint values. At fixed $`\delta`$ the two endpoints relative to the critical contact $`x_c`$ have leading displacements
```math
 \pm \sqrt{\frac{2D_p}{-D_{xx}}}\sqrt{p-p_c(\delta)}+O(p-p_c(\delta)),
```
where the derivatives are evaluated at that contact. Taylor expansion at the smooth maximizer gives this formula using $`D_x=0`$ and $`D_{xx}<0`$.

**Every law in these neighborhoods has exactly one peak**, including those with positive curvature. At the base parameter the density is strictly unimodal. Its mode $`m_0`$ lies strictly to the left of the entire contact window. Indeed, for any smooth unimodal density with exponential tails, $`-(x-m_0)f'(x)\,dx`$ is a probability measure. Integration by parts gives its first two moments about the mode as $`2\mathbb E(Z-m_0)`$ and $`3\mathbb E(Z-m_0)^2`$. Nonnegative variance gives $`|m_0-\mathbb E Z|\le\sqrt{3\mathrm{Var}Z}`$. The boundary terms vanish here by monotonicity in each tail and finiteness of all exponential moments. In the $`Z=48Y`$ scale the [transition moment bounds](beta-transition.md#2-interpolation-in-the-split-parameter) give $`\mathrm{Var}Z<4/(1-12/23)=92/11`$ and $`\mathbb E Z=0`$. Hence $`m_0<5.01`$, whereas the contact window begins above $`5.61`$. The score is strictly negative throughout that compact window and remains so for nearby parameters. To its right the score strictly decreases. To its left it also strictly decreases, and integrability forces it to be positive somewhere to the left. It thus has exactly one zero, giving the claimed peak count.

The [concentration theorem](asymmetric-beta-concentration.md) gives a separate two-dimensional region of failure and a spatial witness there.

## Real tilts and the two orientations

We give the changes required in the [symmetric right-tail proof](beta-right-curvature.md). In this proof all constants are uniform on a fixed compact positive parameter rectangle. Write $`c=1/{\rm B}(a,b)`$, $`m=\min(a,b)`$ and sum over the two labeled pairs $`(j,k)=(a,b),(b,a)`$, including both labels on the diagonal. Define $`\lambda=\lambda(t)>0`$ by
```math
 \pi_j=c e^{\mu t}\Gamma(j)(t\lambda)^{-j},\qquad \sum_{(j,k)}\pi_j=1,\qquad \bar j=\sum_{(j,k)}j\pi_j .
```
The unique solution has $`t\lambda`$ exponentially large in $`t`$, uniformly bounded above and below by exponentials with strictly positive rates for large $`t`$. The equation for the derivative is $`(\log(t\lambda))'=\mu/\bar j`$. Also $`\bar j=m+O(1/t)`$, since the ratio of the two weights for unequal shapes is bounded by $`C e^{-c_1|a-b|t}`$ for the larger shape over the smaller, and $`s e^{-c_1st}=O(1/t)`$. Differentiation gives $`\bar j'=-(\mu/\bar j)\mathrm{Var}_\pi(j)`$. Consequently
```math
 \lambda'/\lambda=\mu/m+O(1/t),\qquad |\lambda''|=O(\lambda).
```
Both labeled weights in the scale equation are needed for uniformity across the diagonal.

Set $`w(t)=t\log t+K(t)`$ and $`v=t\min(U,1-U)`$. The exact joint posterior density for the smaller child's shape label $`j`$ and its argument under the exponential tilt is
```math
 \frac{\pi_j\lambda^j}{\Gamma(j)}v^{j-1}(1-v/t)^{k-1}
 \exp\{w(v)+w(t-v)-w(t)\}\,dv,\qquad 0 < v < t/2 .
```
It follows by putting $`v=tu`$ separately at the two ends of the real split integral. In particular $`w''=1/t+K''>0`$.

We claim $`K'(t)=\lambda(t)+O(t)`$. Here are both tangent comparisons with the two labels retained. Put $`q=w'(t)\ge1+\log t`$. On a fixed interval $`0<v<R`$ the product $`(1-v/t)^{k-1}e^{w(v)}`$ equals $`1+O(v(1+|\log v|))`$ for large $`t`$. Integration against $`v^{j-1}e^{-qv}`$ there gives $`\Gamma(j)q^{-j}(1+O(\log q/q))`$. The errors are uniform since both shapes stay bounded above and away from zero. Convexity gives $`w(t-v)-w(t)\ge-qv`$. Normalization therefore implies
```math
 1\ge(1-O(\log q/q))\sum_j\pi_j(\lambda/q)^j .
```
If $`q<\lambda`$, the sum is at least $`(\lambda/q)^m`$. This first gives $`q\gg\lambda`$ and then $`q\ge\lambda-O(t)`$.

On $`0<v<R`$ the latter inequality gives $`w(t-v)-w(t)\le-c_2\lambda v`$. Beyond $`R`$, convexity makes $`w(v)+w(t-v)`$ nonincreasing through $`t/2`$, while the algebraic factors grow at most polynomially in $`t`$ after taking out $`\lambda^j`$. Thus for fixed $`r>0`$ and sufficiently small fixed $`\eta>0`$,
```math
 \mathbb E_t[v^r e^{\eta\lambda\min(v,1)}]=O_r(\lambda^{-r}).
```
For the upper comparison, take $`T=t+B t/\lambda(t)`$ for sufficiently large fixed $`B`$. The preceding estimate at $`T`$ makes the posterior probability $`v>T-t`$ at most $`O(\lambda^{-2})`$, since $`\lambda(T)=\lambda(t)+O(t)`$. For $`0<v\le T-t`$, convexity gives $`w(T-v)-w(T)\le-qv`$. Extending this last Laplace integral to $`R`$ bounds its mass above and gives
```math
 1-O(\lambda^{-2})\le (1+O(\log q/q))\sum_j\pi_j(T)(\lambda(T)/q)^j .
```
When $`q>\lambda(T)`$ the sum is at most $`(\lambda(T)/q)^m`$. Hence $`q\le\lambda+O(t)`$ as claimed.

The moment estimate for $`v`$ can now be sharpened. In $`[0,R]`$ replace the exponent $`w(t-v)-w(t)`$ by $`-\lambda v`$ with error $`O(\lambda v^2+tv)`$, both exponents being at most $`-c_2\lambda v`$. Gamma integration as above, including the factor $`1+O(v(1+|\log v|))`$, gives
```math
 \mathbb E_t v=(\bar j/\lambda)(1+O(t/\lambda)),\qquad
 \mathbb E_t v^2=O(\lambda^{-2}).
```
Integrating the mean estimate over a bounded displacement $`h/\sqrt\lambda`$ gives
```math
 K(t+h/\sqrt\lambda)-K(t)-hK'(t)/\sqrt\lambda
 =\frac{\mu}{2m}h^2+O_h(1/t+t/\sqrt\lambda).
```
Thus the centered tilt $`(Y-K'(t))/\sqrt\lambda`$ converges to the corresponding normal of variance $`\mu/m`$ along every parameter sequence with a limit in the rectangle. The same bounds at larger fixed positive and negative $`h`$ give moment convergence, in particular $`K''(t)=O(\lambda)`$. Integrating $`K'=\lambda+O(t)`$ also gives $`K(t)\asymp\lambda(t)`$ and $`2K(t/2)-K(t)\le-c_3\lambda(t)`$ for large $`t`$, because $`\lambda'/\lambda`$ is bounded above and bounded away from zero.

## The centered contour and Fourier inversion

Write $`P_k(z)=z^{k-1+z}`$ with the principal logarithm, $`C(t,y)=M(t+iy)/M(t)`$, and $`z=t+iy`$. The convolution in the split transform is now between $`P_a M`$ and $`P_b M`$ with prefactor $`c e^{\mu z}z^{1-a-b-z}`$. Deform through $`t/2`$ and $`t/2+iy`$ as in the [symmetric contour identity](beta-right-curvature.md#a-contour-identity-with-two-frequency-ranges). Integrability at the endpoints follows from $`a,b>0`$. The two horizontal pieces, with their separate labels, give
```math
 C(t,y)=\mathbb E_t[\rho_j R_k(v) C(t-v,y)]+\mathcal V,\qquad
 \rho_j=e^{i\mu y}(t/z)^j,\qquad
 R_k(v)=\frac{P_k(z-v)P_k(t)}{P_k(z)P_k(t-v)}.
```
Integrating $`(\log P_k)'`$ on the horizontal segments gives $`|R_k|\le e^{C_4v/t}`$ everywhere and $`|R_k-1|=O(vy/t)`$ on $`0\le y\le1`$, exactly as in that identity.

For the vertical term, concavity of $`r\mapsto\Re[(t/2+ir)\log(t/2+ir)]`$ gives the factor $`2^{-t}`$ in the exponential powers. With $`s=y/t`$ the integral of the remaining algebraic factors is bounded by a constant times
```math
 (1+s)^{1-a-b}\int_0^s(1+u)^{a-1}(1+s-u)^{b-1}\,du=O(1).
```
Split at $`s/2`$ to get the bound uniformly from the positive lower bound for both parameters. The real transforms contribute $`e^{2K(t/2)-K(t)}`$. In particular $`|\mathcal V|\le C_5 e^{-c_5\lambda}`$ for all $`y`$. If $`|C(t/2,r)|\le D(1+\sqrt{\lambda(t/2)}\,r)^{-N}`$ for all $`r`$, apply this estimate to just the factor with frequency at least $`y/2`$. Since $`\lambda(t)/\lambda(t/2)\le e^{O(t)}`$, this improves the bound to $`C_N e^{-c_6\lambda}D(1+\sqrt\lambda\,y)^{-N}`$.

For fixed $`y\in[0,1]`$ expand $`C(t-v,y)`$ to first order in $`v`$. Its second tilt derivative is bounded by $`2K''(t-v)=O(\lambda(t))`$. Replacing $`R_k`$ by one costs $`O(\mathbb E_t v/t)`$. Thus, writing $`L=(\mathbb E_t\rho_j-1)/\mathbb E_t(v\rho_j)`$, the contour identity gives
```math
 \partial_t C=L C+O(1).
```
Indeed $`|\mathbb E_t(v\rho_j)|\asymp\mathbb E_t v`$ since $`\rho_j=e^{i\mu y}(1+O(y/t))`$. The same expansion in the numerator gives
```math
 (\mathbb E_t v)L=1-e^{-i\mu y}+O(y/t).
```
The real part of $`i(1-e^{-i\mu y})`$ is $`-\sin(\mu y)\le-c_7 y`$ since $`\mu`$ stays bounded away from zero and $`\mu\le\log2`$. For $`G=e^{-iyK'(t)}C`$, the identity $`\partial_yG=i e^{-iyK'(t)}\partial_t C`$ now yields, by variation of constants,
```math
 |C(t,y)|\le e^{-c_8\lambda y^2}+C_8/\sqrt\lambda .
```
In particular for each fixed $`N`$, this gives $`D_N(1+q)^{-N}`$ through $`q=\sqrt\lambda\,y\le t^2`$.

To continue this envelope to all frequencies, choose $`T`$ sufficiently large and use bounded-tilt Fourier decay to start with a common $`D`$ on $`[T/2,T]`$. At a first contact beyond $`T`$, consider $`q>t^2`$. Divide the horizontal estimate by $`D(1+q)^{-N}`$. The ratio is at most
```math
 (1+(y/t)^2)^{-m/2}\mathbb E_t e^{C_N v}
 \le (1+(y/t)^2)^{-m/2}(1+O_N(1/\lambda)).
```
Here $`\lambda(t)/\lambda(t-v)\le e^{C v}`$, and the exponential-moment bound for $`v`$ with $`r=1`$ controls the expectation, since $`v\le t/2`$ and $`\lambda`$ grows exponentially. The saving from the prefactor is at least $`c_9\min(1,(y/t)^2)`$, with $`(y/t)^2>t^2/\lambda`$. This absorbs both the horizontal error and the normalized vertical term above. Continuity and uniform Fourier decay on any compact tilt interval ensure that first contact cannot escape to infinite frequency. This proves the envelope.

Fourier inversion now gives uniform convergence of the densities of the centered tilts, with every fixed spatial derivative, to the corresponding Gaussian densities. At $`x=K'(t)\sim\lambda(t)`$ the log curvature in entropy units is therefore asymptotic to $`-m/(\mu x)`$. The strictly increasing map $`K'`$ covers all positive $`x`$ and is bounded uniformly on bounded tilts. Rescaling from $`Y`$ to $`X`$ proves the theorem. The coefficient agrees with the right probability-tail exponent of [Alsmeyer and Dyszewski, Theorem 4.1](https://arxiv.org/abs/1510.06451). The curvature conclusion uses the derivative inversion above.
