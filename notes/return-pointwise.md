# The variance needed to remove a shrinking curvature violation

**Research note · 8 December 2026.** Proposed proof awaiting independent review. A return to log-concavity would require the [split residual](split-response.md) to outweigh the variance contribution throughout a whole interval immediately before the return point. The exponent and the leading constant can be read from the same polynomials that control [the first rank witnessing failure](transition-branches.md). The argument does not assume that a return occurs.

## The statement

Use $`X=-Y_a`$ in entropy units as in the rank argument. Let $`b>0`$ be a log-concave parameter with failures on one adjacent open interval. Write $`a=b\pm\delta`$ on this side, $`\delta>0`$. Let $`S(a)`$ be the least Gaussian variance yielding log-concavity and $`w(a)`$ the largest length of a component of positive log curvature. Use the [rank profile notation](transition-branches.md#the-rank-resolution-constant)
```math
 \delta=t^q,\qquad w(a)\sim c t^d=c\delta^\beta,\qquad
 \tau_* = \max_{i:d_i=d}\tau_i,\qquad C=c^2\tau_* .
```
Here $`\tau_i`$ is the variance at which the largest value of the Gaussian average of the polynomial $`P_i^*`$ becomes zero. In particular $`\tau_*>0`$. Reflection does not affect $`S,w`$ or the rank-resolution constant $`\Lambda`$.

**Theorem.** As $`\delta\downarrow0`$,
```math
 S(a)\sim \tau_* w(a)^2\sim C\delta^{2\beta},\qquad
 S(a)N_{\min}(a)\longrightarrow\tau_*\Lambda .
 \tag{1}
```
Moreover, write $`\Sigma(\delta)=S(b\pm\delta)`$. For some $`\epsilon>0`$,
```math
 \Sigma'(\delta)=2\beta C\delta^{2\beta-1}(1+O(\delta^\epsilon)).
 \tag{2}
```
In fact $`\Sigma(\delta)/(C\delta^{2\beta})`$ is smooth up to zero after a positive integer power substitution in $`\delta`$. This requires more than formally differentiating (1).

For a return $`a=b-\delta`$ the [residual formula](split-response.md#strict-cancellation-on-an-open-parameter-interval) consequently gives, simultaneously at all contacts of order $`m`$ at variance $`S(a)`$,
```math
 \frac{-\mathcal R_m}{V'(a)\partial_y^m L/2}
  =1+\frac{S'(a)}{V'(a)}
  =1+\frac{2\beta C}{|V'(b)|}\delta^{2\beta-1}(1+o(1))
 \tag{3}
```
for every sufficiently small $`\delta>0`$. Here $`V(a)=\operatorname{Var}(Y_a)`$, and for $`m=2`$ the numerator uses exactly the original residual. Thus for $`2\beta<1`$ the ratio diverges, for $`2\beta=1`$ its limit exceeds one, and for $`2\beta>1`$ it approaches one from above. At a transition into failure, the sign of the second term following the 1 in the final expression reverses. If the only contact at $`b`$ is quadratic and transverse, then $`\beta=1/2`$, $`\tau_*=1/4`$, recovering the usual heat derivative rule.

## The local heat profiles

Write $`f_a`$ for the density, $`r_a=(\log f_a)'`$, $`L_a=r_a'`$ and $`L(a,s,y)`$ for the log curvature after smoothing at variance $`s`$. Put $`\rho=ct^d`$. For each $`i`$ with $`d_i=d`$ let $`l_i`$ be the left endpoint of the component, and let $`H_i`$ be its [profile exponent](transition-branches.md#contacts-and-opening-orders). We claim
```math
 t^{-H_i}L(a,\tau\rho^2,l_i+\rho y)
 \longrightarrow Q_i(\tau,y)=\mathbb E P_i^*(y+\sqrt\tau Z)
 \tag{4}
```
locally uniformly for real $`y`$ and $`\tau>0`$, with $`Z`$ standard normal.

Here is a local argument also useful for contacts whose position is unknown. Near a limiting contact $`x_0`$, consider centers $`x_n\to x_0`$, scales $`\rho_n\to0`$ and normalizers $`D_n>0`$ bounded below by some fixed power of $`\rho_n`$ times a positive constant. Suppose
```math
 D_n^{-1}L_{a_n}(x_n+\rho_n z)\longrightarrow P(z)
```
locally uniformly, with a bound by $`C_1(1+|z|)^M`$ whenever the spatial argument stays in a fixed neighborhood, and with $`D_n`$ bounded above. For Gaussian variance $`\tau\rho_n^2`$ and location $`x_n+\rho_n y`$, the normalized smoothed curvature converges to $`\mathbb E P(y+\sqrt\tau Z)`$.

Indeed, place the two spatial derivatives on the density. Contributions outside the neighborhood to the density and its first two derivatives are exponentially small in $`1/\rho_n^2`$, locally uniformly for $`\tau>0`$ and bounded $`y`$, by the [uniform bounds on the densities and derivatives](beta-left-curvature.md#1-real-estimates-and-uniformity). The density denominator tends to $`f_b(x_0)>0`$. Within the neighborhood, after normalizing the weight $`f_{a_n}(x_n+\rho_n z)\varphi_\tau(y-z)`$ where $`\varphi_\tau`$ is the Gaussian density, log curvature is the expectation of $`L_{a_n}`$ plus the variance of $`r_{a_n}`$ up to the exponentially small error. The score differs from $`r_{a_n}(x_n)`$ by at most $`C_2\rho_n D_n (1+|z|)^{M+1}`$ by integration. Hence its variance is $`o(D_n)`$. Dominated convergence gives the result. Taking $`x_n=l_i`$, $`\rho_n=\rho`$, $`D_n=t^{H_i}`$ and using the factorization in the rank proof gives (4).

For $`\tau<\tau_*`$ positive, (4) detects a positive curvature value. Thus $`\liminf S(a)/\rho^2\ge\tau_*`$. For the reverse bound let $`s_n=S(a_n)`$ and take a last contact $`x_n`$. By [uniform localization and continuity](gaussian-criterion.md#three-equations-for-a-whole-parameter-interval), $`s_n\to0`$ and after extracting a subsequence $`x_n`$ tends to some zero $`x_0`$ of $`L_b`$. Set $`\rho_n=\sqrt{s_n}`$ and, for the local complex zeros $`z_j`$ in the contact disk of multiplicity $`M`$, let
```math
 D_n=\prod_{j=1}^M\max(\rho_n,|x_n-z_j|).
```
Exactly as in the [compactness argument for ranks](transition-branches.md#positivity-below-the-threshold), the normalized curvatures have a subsequential local limit $`P`$, a nonzero real polynomial, by taking limits of the normalized affine factors. The polynomial bound used above follows from the product, and $`D_n\ge\rho_n^M`$. Thus $`\mathbb E P(Z)=0`$ by the contact condition. A nonzero polynomial with this property must be strictly positive on a closed interval of nonzero length. So one of the positive components has width at least a constant times $`\rho_n`$ within distance $`O(\rho_n)`$ of $`x_n`$. Since $`\rho_n/\rho`$ is bounded below, this forces $`\rho_n=O(\rho)`$ and that component must have $`d_i=d`$ after taking a subsequence. The scaled positions $`(x_n-l_i)/\rho`$ are bounded and may be taken to converge. By (4) the limiting quotient $`s_n/\rho^2`$ cannot exceed $`\tau_i`$, since above $`\tau_i`$ the polynomial average is strictly negative everywhere. This proves (1) using $`N_{\min}w^2\to\Lambda`$. It also proves that all last contacts for small $`t`$ lie in bounded scaled neighborhoods of the indicated components.

## A uniqueness lemma on a narrowing sector

We give the analytic details to control derivatives of (1) even when different contact locations compete or a multiple root persists. For a positive integer $`k`$ consider functions holomorphic on some region
```math
 0<|r|<r_0,\qquad |\arg r|<\pi/(2k)-B |r|^\alpha
 \qquad(B,\alpha>0)
```
and admitting an expansion with uniform remainder bounds
```math
 \left|g(r)-\sum_{j=0}^{n-1}g_j r^j\right|
 \le A^{n+1} n^{n/k}|r|^n\qquad(n\ge1).
 \tag{5}
```
All functions below are bounded near zero in this region. We work with germs, reducing the radius and widening the angular loss if needed. The restriction to the positive ray is smooth up to zero with these Taylor coefficients. Indeed Cauchy's estimate on disks of radius a small fixed multiple of the positive argument differentiates every finite expansion with loss of the corresponding powers of $`r`$.

**Uniqueness.** If all $`g_j`$ are zero, then $`g`$ vanishes identically as a germ. In fact take $`n=\lfloor c|r|^{-k}\rfloor`$ for small enough $`c>0`$ in (5) to get $`|g(r)|\le C e^{-c'|r|^{-k}}`$. In the variable $`z=r^{-k}`$ the domain contains all sufficiently large points of the right half-plane with $`\Re z>C_1|z|^{1-\alpha/k}`$. Take $`0<\theta<\min(1,\alpha/k)`$ and set $`z=w+w^{1-\theta}`$ with the principal power. For $`\Re w>R`$ sufficiently large, the real part of the added term is at least $`\sin(\pi\theta/2)|w|^{1-\theta}`$ and $`|z|\sim|w|`$ uniformly. Thus $`G(w)=g(z^{-1/k})`$ is holomorphic there and satisfies $`|G(w)|\le C e^{-c_2|w|}`$. The resulting half-plane uniqueness statement is [Gillam and Gurarii, *On a Watson-like Uniqueness Theorem and Gevrey Expansions*, Lemma 2, p. 3](https://arxiv.org/pdf/math/0508425#page=3), after translation. Here is a direct proof. For sufficiently small real $`v`$, the integral
```math
 \int_{\mathbb R}G(x+iy)e^{v(x+iy)}\,dy
```
is independent of $`x>R`$ by contour translation and vanishes as $`x\to\infty`$. For fixed $`x`$ it is analytic in $`v`$ in a strip about the whole real axis. Hence it vanishes for all real $`v`$, so Fourier uniqueness gives $`G=0`$. This proves the claim.

**Operations.** These germs are closed under sums, products, reciprocals with nonzero constant term and division by $`r`$ when the constant term vanishes. For detail, (5) bounds $`|g_j|\le A^{j+1}j^{j/k}`$ for $`j\ge1`$ by taking a limit on the positive ray. For products, truncate the first factor at order $`n-1`$ and expand the second through degree $`n-1-j`$ in the term of index $`j`$. Use $`j^j(n-j)^{n-j}\le n^n`$ and absorb the number of terms in the exponential constant. For reciprocals the formal coefficients $`h_n=-g_0^{-1}\sum_{j=1}^n g_j h_{n-j}`$ satisfy $`|h_n|\le C D^n n^{n/k}`$ by induction with $`D`$ large enough that $`A\sum_{j\ge1}(A/D)^j<|g_0|`$. Multiplying the truncation by $`g`$ gives the remainder bound by the same product estimate, then divide by $`g`$ bounded away from zero. Division by the coordinate follows directly from (5) at $`n+1`$. Substitution $`r=v^e`$ for a positive integer $`e`$ gives the class of order $`ke`$ by using (5) at $`\lceil n/e\rceil`$. Complex conjugation combined with reflection $`r\mapsto\bar r`$ preserves these properties.

With additional holomorphic variables and uniform estimates on compact subsets, Cauchy's formula allows differentiation and contour integration in those variables. It also permits substitution of a germ into such a variable near its limiting value, by integrating against the reciprocal of the difference from a contour point. All the algebra bounds just proved are uniform on compact contours with denominators bounded away from zero.

Consequently a monic polynomial with coefficients in this class admits all its roots in the same type of class after a common power substitution, with the order changed accordingly. The argument is the [elementary induction on the degree](transition-branches.md#quasianalytic-root-branches). Separate distinct groups by contours and Newton's identities, center coincident roots, and if a centered coefficient is nonzero take the least ratio of its order of vanishing to its index across the nonzero coefficients. Uniqueness ensures that these orders are finite. Clear the denominator by a power substitution, rescale the root by the numerator power and divide out the resulting coordinate power. At zero the new centered polynomial has at least two distinct roots. Induction and common multiples of the substitutions finish the construction. On the positive ray any two branches either coincide or are eventually distinct by uniqueness. Applying the same argument to the difference from the reflected conjugate selects the real branches.

## The two contour polynomials at a positive heat scale

Set $`k=2d`$. Replace the center $`l_i(t)`$ in (4) by its Taylor polynomial $`p_i(t)`$ through degree $`d`$. The difference is $`o(\rho)`$ and the limit (4) is unchanged. Put
```math
 t=r\lambda^{-1/k},\qquad
 a=b\pm t^q,\qquad s=c^2\tau_* r^k,\qquad
 x=p_i(t)+ct^d y
```
for $`\lambda`$ in a small complex disk about 1 with the power fixed at 1 there. For real positive variables this amounts to $`s=\tau_*\lambda\rho^2`$. The essential point is that varying $`\lambda`$ on a fixed complex contour does not rotate the Gaussian in the $`r`$-variable.

Write $`\phi_a(\xi)`$ for the transform of the original, unreflected $`X_a`$, and $`\mu_a`$ for the mean split entropy. In our reflected coordinates the smoothed density is given by
```math
 G_i(r,\lambda,y)=\frac1{2\pi\mu_a}
 \int_{\mathbb R}\phi_a(\xi)
 \exp\left(\frac{i\xi x}{\mu_a}
          -\frac{c^2\tau_* r^k\xi^2}{2\mu_a^2}\right)d\xi .
 \tag{6}
```
We show that (6) belongs to the class (5), uniformly for $`\lambda`$ near 1 and $`y`$ in any fixed bounded complex disk.

By the [complex parameter estimate](parameter-count.md#a-shrinking-complex-neighborhood-with-fourier-decay) the absolute transform is at most $`C\exp(-b_1 u+C|r|^q u\log(1+u))`$, $`u=|\xi|`$, with $`b_1>0`$. The linear exponential in (6) costs at most $`\exp(C|r|u)`$ since $`x/\mu_a`$ tends to a real constant and the coordinate expressions are analytic. For $`|\arg r|<\pi/(2k)-B|r|`$, with $`B`$ sufficiently large, the real part of $`r^k/\mu_a^2`$ is at least $`c_1 |r|^{k+1}`$, since $`\mu_a=\mu_b+O(|r|^q)`$ with $`q\ge1`$ and $`\mu_b>0`$. The Gaussian thus absorbs the logarithmic loss at high frequencies. More explicitly
```math
 \sup_{u\ge0}\big(C |r|^q\log(1+u)-c_2 |r|^{k+1}u\big)
 = O(|r|^q(1+|\log|r||)).
```
So the integrand including the prefactor is bounded by $`C'e^{-b_2u}`$ for some $`b_2>0`$. At each fixed frequency it is also holomorphic in a full disk $`|r|\le R_u=\eta(1+u)^{-1/k}`$ with the same bound after decreasing $`b_2`$ and choosing $`\eta>0`$ small. On this disk the Gaussian costs at most $`\exp(C\eta^k u)`$ and $`(1+u)^{-q/k}\log(1+u)`$ is bounded.

Use Cauchy's estimate on the full disk to expand the integrand in $`r`$ through degree $`n-1`$. The remainder on the sector is bounded by
```math
 C' e^{-b_2u} 4^{n+1} (|r|/R_u)^n .
```
Indeed use the ordinary geometric remainder if $`|r|<R_u/2`$, and otherwise bound the function on the sector and each of the $`n`$ Taylor terms separately. Integration of $`(1+u)^{n/k}e^{-b_2u}`$ gives (5) by the gamma integral and Stirling's bound. This proves the required uniformity.

The leading value of $`G_i`$ is $`f_b(x_0)>0`$. Hence the scaled curvature
```math
 F_i(r,\lambda,y)=c^{-2}t^{-H_i-2d}\partial_y^2\log G_i
```
also belongs to the class. In fact (4) forces all coefficients below degree $`H_i+2d`$ of the log derivative to vanish on real arguments, hence by holomorphy also for complex $`\lambda,y`$. Coordinate division applies, and $`F_i(0,\lambda,y)=Q_i(\tau_*\lambda,y)`$.

Take a sufficiently large circle in the complex $`y`$-plane containing all zeros of $`Q_i(\tau_*,\cdot)`$ and all relevant bounded scaled contact positions. The function $`F_i`$ stays nonzero on the contour for small $`r`$ and complex $`\lambda`$ near 1. Its roots inside give a monic polynomial by contour integration of their power sums as in the [root branch proof](transition-branches.md#quasianalytic-root-branches). Its coefficients are in the class (5) with holomorphic variable $`\lambda`$. Denote its discriminant by $`D_i(r,\lambda)`$. At $`r=0`$ this is the discriminant of $`Q_i(\tau_*\lambda,\cdot)`$ made monic. It is a polynomial in $`\lambda`$ which is not identically zero. Indeed if $`j=\deg P_i^*`$ then for large $`\tau`$ the polynomials $`\tau^{-j/2}Q_i(\tau,\sqrt\tau y)`$ converge coefficientwise to a nonzero multiple of $`H_j(y)=\mathbb E(y+Z)^j`$, which has only simple complex roots. A multiple root would be shared by $`H_{j-1}`$ since $`H_j'=jH_{j-1}`$, and then by all lower polynomials by $`H_n=yH_{n-1}+(n-1)H_{n-2}`$, impossible for $`H_0=1`$.

Now apply the same contour construction **in $`\lambda`$** to the product of the finitely many $`D_i(r,\lambda)`$ around 1. The product at $`r=0`$ has an isolated zero there by the maximizing profiles and the preceding nonvanishing argument. This gives a monic polynomial of fixed positive degree in $`\lambda`$ with coefficients in the class (5). By localization and (1), for every sufficiently small $`t>0`$,
```math
 \lambda=\frac{\Sigma(t^q)}{c^2\tau_* t^k},\qquad r=t\lambda^{1/k}
```
solve this polynomial, since at a last contact the spatial zero is multiple.

After $`r=v^e`$ all its real roots are branches $`\lambda_j(v)`$ smooth up to zero with value 1. Each gives
```math
 t^{1/e}=v\lambda_j(v)^{-1/(ke)},
```
an invertible smooth change on the positive half-interval up to zero with derivative 1 there. Distinct branches remain disjoint as functions of $`t`$, since equal $`t,\lambda`$ give equal $`r`$. By continuity of $`\Sigma`$ one of these branches gives the last variance throughout a sufficiently small positive interval. Thus $`\Sigma(\delta)/(C\delta^{2\beta})`$ is smooth as a function of $`\delta^{1/(qe)}`$ up to zero with value 1 there. This proves (2) by differentiation.

Along the selected branch substitute $`\lambda_j(v)`$ in each spatial contour polynomial. By the operations above its coefficients again lie in the corresponding class, so a further common power substitution separates all real roots and fixes their multiplicities. Each real root inside a chart gives a true zero of the smoothed curvature, and all contacts are covered by the charts. Overlap between charts causes no difficulty, since the derivative identity is local at each zero. In particular every contact lies on a differentiable curve of constant order for all sufficiently small positive displacements. Differentiating the contact equations as in the [split response proof](split-response.md#strict-cancellation-on-an-open-parameter-interval) now gives (3) at every such point, since $`V'(b)<0`$.
