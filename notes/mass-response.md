# The sign of the response from small subtrees

**Research note · 8 December 2026.** Proposed proof awaiting independent review. The [root response](root-response.md) at the known contact is negative. Here we prove that at *any* quadratic contact the response from all sufficiently small subtrees is positive. The cutoff is in subtree mass. We also obtain a sign for each sufficiently small mass separately. We do not determine the sign of the intervening contributions.

Write $`Y_a=\mu_a X_a`$ in entropy units, with $`U\sim\operatorname{Beta}(a,a)`$, $`H(u)=-u\log u-(1-u)\log(1-u)`$ and $`\mu_a=\mathbb EH(U)`$. Write $`f_a`$ for the density, $`L_a=(\log f_a)''`$ and $`V(a)=\operatorname{Var}(Y_a)`$. Fix $`a>0`$. Use independent splits of parameter $`a`$ until a subtree first has mass $`p\le\epsilon`$, where $`0<\epsilon<1`$. At these leaves attach independent copies of $`Y_\beta`$, multiplied by their masses. Include the toll $`p(\mu_a-H(U))`$ at each internal node of mass $`p`$. Call the resulting density $`f_{\epsilon,\beta}`$ and its log curvature $`L_{\epsilon,\beta}`$. The split recursion gives $`f_{\epsilon,a}=f_a`$.

**Theorem.** For every fixed nonnegative integer $`j`$,
```math
 \frac{1}{\epsilon}\left.\partial_\beta f_{\epsilon,\beta}^{(j)}\right|_{\beta=a}
 \ \longrightarrow\ \frac{1-q}{2\mu_a} V'(a)\, f_a^{(j+2)},
 \qquad q=\mathbb E[U^2+(1-U)^2]=\frac{a+1}{2a+1},
 \tag{1}
```
uniformly on the line as $`\epsilon\downarrow0`$. In particular at a point $`x`$ with $`L_a(x)=L_a'(x)=0`$,
```math
 \lim_{\epsilon\downarrow0}
 \frac{1}{\epsilon}\left.\partial_\beta L_{\epsilon,\beta}(x)\right|_{\beta=a}
 =\frac{1-q}{2\mu_a}V'(a)L_a''(x).
 \tag{2}
```
Here $`V'(a)<0`$ for every $`a>0`$. Thus if $`L_a''(x)<0`$, increasing the descendant parameter strictly increases log curvature there for every sufficiently small cutoff. Even the band of nodes of masses in $`(\rho\epsilon,\epsilon]`$ alone has positive response for each fixed $`0<\rho<1`$ and small enough $`\epsilon`$.

To see (2) from (1), the derivative of log density is the density derivative divided by $`f_a`$. Write $`r=(\log f_a)'`$. Then $`(f_a''/f_a)''=(L_a+r^2)''=L_a''+2L_a^2+2rL_a'`$. The response of a band is the difference of the responses at the two cutoffs by the chain rule. This can also be seen by attaching a two-parameter subtree at each first crossing of the larger cutoff. The number of affected nodes above the smaller cutoff has moments of every order as shown below. Differentiating their split probabilities is legitimate since the beta scores have moments of every order. More explicitly one can sum over the generations, using Cauchy–Schwarz and the geometric bound below for the probability that a generation is reached. At fixed cutoff each generation has at most the reciprocal cutoff many active nodes. Conditional Fourier bounds using the largest leaf as below give the same differentiation for spatial derivatives. No parameter derivatives of a moving cutoff are taken since the masses are functions of the realized split proportions.

## The variance is strictly completely monotone

Let $`\psi_1`$ be the trigamma function. Two differentiations of the beta integral give
```math
 \operatorname{Var}(H)=q\psi_1(a+1)-\psi_1(2a+1).
```
Indeed the two terms of $`H^2`$ after symmetry have weights $`q`$ and $`1-q`$, with squared digamma differences $`(\psi(a+2)-\psi(2a+2))^2`$ and $`(\psi(a+1)-\psi(2a+2))^2`$. Their weighted mean before squaring is $`-\mu_a`$, leaving a variance $`q(1-q)/(a+1)^2`$ after subtracting $`\mu_a^2`$. The other terms are $`q\psi_1(a+2)-\psi_1(2a+2)`$. Applying the trigamma recurrence and $`q/(a+1)=1/(2a+1)`$ gives the formula.

The split recursion now gives
```math
 V(a)=\frac{\operatorname{Var}(H)}{1-q}
 =\frac{g(a)-g(2a)}a=\int_1^2 -g'(au)\,du,\qquad
 g(t)=(1+t)\psi_1(1+t).
```
From $`\psi_1(1+t)=\sum_{k\ge1}(t+k)^{-2}`$, integrate the terms using the Laplace transform of $`s`$ and integrate by parts to obtain
```math
 g(t)=1+\int_0^\infty e^{-(1+t)s}
 \frac{d}{ds}\left(\frac{s}{1-e^{-s}}\right)\,ds .
```
The derivative in the integrand is positive by $`e^s>1+s`$. Differentiating the integral gives $`(-1)^k V^{(k)}(a)>0`$ for every $`k\ge0`$, also at zero by right limits.

## A mass-biased path

At generation $`n`$ of the uncut tree the expected sum of squared masses is $`q^n`$. Hence the probability that any internal vertex occurs at that generation is at most $`\epsilon^{-2}q^n`$. Each generation has at most $`1/\epsilon`$ internal vertices, so the stopped tree is finite almost surely and the number $`M`$ of leaves has all moments for fixed $`\epsilon`$.

Write $`\phi_\beta`$ for the characteristic function of $`Y_\beta`$, $`\phi=\phi_a`$, and $`\dot\phi=\partial_\beta\phi_\beta|_{\beta=a}`$. We use
```math
 |\phi(t)|\le C e^{-c|t|},\qquad
 |\dot\phi(t)|\le C t^2 e^{-c|t|},\qquad
 \lim_{t\to0}\frac{\dot\phi(t)}{t^2}=-\frac{V'(a)}2 .
 \tag{3}
```
For the parameter derivative the [shrinking complex neighborhood](parameter-count.md#a-shrinking-complex-neighborhood-with-fourier-decay) gives exponential decay at fixed real frequency for the transform of $`X_a`$, losing at most a logarithm by Cauchy's estimate. Changing to $`Y_a=\mu_a X_a`$ introduces a frequency derivative times a linear factor. This derivative has exponential decay by the [tilted transform bounds](beta-left-curvature.md#1-real-estimates-and-uniformity) and Cauchy's estimate in frequency. All such estimates hold locally uniformly in the positive real parameter. At the origin one can differentiate the uniformly bounded small-frequency iterates in the split parameter by the [parameter argument](parameter-count.md#complexification-of-the-split-parameter). For precision, those same estimates hold for complex frequency on a sufficiently small disk by replacing $`t`$ by $`|t|`$ in the induction and bounding the toll factor by $`e^{|t|\sup|C_z|}`$. This gives local joint holomorphy by normal families and uniqueness on real arguments, hence the stated Taylor coefficient.

Conditionally on the stopped tree the characteristic function is an exponential of the accumulated toll times $`\prod_i\phi_\beta(p_i t)`$. Differentiation in $`\beta`$ and spatial Fourier inversion to any fixed order are legitimate for fixed cutoff. Indeed $`\max p_i\ge 1/M`$, so either the factor at this largest leaf or its derivative gives a bound $`C_k M^k(1+|t|)^{-k}`$ for arbitrary $`k`$, with a further factor $`M`$ for the sum. The remaining undifferentiated factors have modulus at most one.

Choose a path by picking either child with probability equal to its mass fraction at every split. The successive retained fractions $`B_i`$ are independent with law $`\operatorname{Beta}(a+1,a)`$ since the density of a selected fraction is twice the original beta density times that fraction. Put
```math
 p_0=1,\qquad p_i=B_1\cdots B_i,\qquad
 s_i=p_{i-1}(1-B_i),\qquad
 N=\min\{i:p_i\le\epsilon\}.
```
Each leaf has conditional selection probability equal to its mass. With all other subtrees averaged out at $`\beta=a`$, the Fourier transform of the density derivative divided by $`\epsilon`$ is therefore
```math
 \mathbb E\left[
 \frac{\dot\phi(tp_N)}{\epsilon p_N}\,F_N(t)\right],
 \qquad
 F_n(t)=
 \exp\!\left(it\sum_{i=1}^n p_{i-1}(\mu_a-H(B_i))\right)
 \prod_{i=1}^n\phi(ts_i).
 \tag{4}
```
The factor $`1/p_N`$ undoes the mass bias. For deterministic $`m`$, $`\mathbb E[F_m(t)\phi(tp_m)]=\phi(t)`$ by the split identity and symmetry. Also
```math
 |F_n(t)-F_m(t)|\le C_t\sum_{i=m+1}^n p_{i-1}\quad(n\ge m).
```
The expected infinite sum on the right is $`q^m/(1-q)`$ because $`\mathbb EB_i=q`$. Thus $`F_m(t)`$ tends in mean to a limit with expectation $`\phi(t)`$.

## Overshoot and Fourier inversion

Let $`D=-\log B_1`$, with continuous law, mean $`\mu_a`$ and $`\mathbb E e^{-D}=q`$. For $`y=\log(1/\epsilon)`$ the ratio $`p_N/\epsilon`$ is the exponential of minus the overshoot of $`y`$ by the walk of successive independent copies of $`D`$. In particular
```math
 \lim_{\epsilon\downarrow0}\mathbb E[p_N/\epsilon]
 =\frac{1-q}{\mu_a}.
```
Indeed, summing over the last partial sum before crossing gives the renewal convolution (including time zero) with
$`h(y)=\mathbb E[e^{y-D}\mathbf1_{\{D\ge y\}}]`$ for $`y\ge0`$. This continuous function is dominated by the decreasing integrable tail $`\Pr(D\ge y)`$ and is directly Riemann integrable. Its integral is $`1-q`$ by Tonelli. Apply [Gallager, *Discrete Stochastic Processes*, Theorem 4.7.3](https://ocw.mit.edu/courses/6-262-discrete-stochastic-processes-spring-2011/931ffa0940899c27f34b71ad64fd2bb0_MIT6_262S11_chap04.pdf#page=47). The time-zero term tends to zero. Conditioning on the first $`m`$ steps gives the same limit for each fixed initial segment, since it only subtracts a finite displacement from $`y`$. The ratio is bounded by one. Approximate $`F_N`$ by $`F_m`$ using the preceding estimate and $`\Pr(N<m)\to0`$, then send $`m`$ to infinity. Thus
```math
 \mathbb E[(p_N/\epsilon)F_N(t)]\longrightarrow
 \frac{1-q}{\mu_a}\phi(t).
```
By (3) and $`p_N\le\epsilon`$, (4) converges pointwise to $`-t^2 V'(a)(1-q)\phi(t)/(2\mu_a)`$.

For domination put $`W=\max(p_N,s_1,\ldots,s_N)`$. For every $`k>0`$, $`\sup_{0<\epsilon<1}\mathbb E W^{-k}<\infty`$. Indeed take an integer $`m`$ with $`am>k`$. If $`W<\delta<1/(2m+2)`$ then $`N>m`$ since the masses sum to one. Throughout the first $`m`$ steps $`p_{i-1}>1/2`$, so $`1-B_i<2\delta`$. By independence the probability of this is $`O_m(\delta^{am})`$. The claim follows by integrating the tail. Using (3) for the terminal derivative and exponential decay on the largest mass, the absolute value in (4) is bounded in expectation by $`C t^2\mathbb E e^{-c W|t|}`$. This is integrable uniformly against every fixed power of frequency, with a common integrable majorant by the inverse moment bounds. Fourier inversion proves (1).

## The response per unit of logarithmic mass

We can remove the restriction that the mass band have a fixed ratio. Put $`s=-\log p`$ for the mass $`p`$ arriving at a node, and alter its local split parameter from $`a`$ to $`a+\delta h(s)`$, using the corresponding centered toll. Here $`h`$ is bounded and measurable with compact support in $`[0,\infty)`$. The derivative of the density at $`\delta=0`$ has the form
```math
 h(0)b(x)+\int_0^\infty h(s) k(s,x)\,ds .
```
The root term $`b`$ is the density derivative for a change at the root alone. The following stronger version of (1) holds, with uniform spatial convergence for every fixed derivative order,
```math
 e^s\partial_x^j k(s,x)\longrightarrow
 \frac{(1-q)V'(a)}{2\mu_a} f_a^{(j+2)}(x)\qquad(s\to\infty).
 \tag{5}
```
Consequently, at every quadratic contact the response of log curvature per unit of logarithmic mass is strictly positive for all sufficiently large $`s`$. The same holds for any nonnegative profile of positive integral supported sufficiently far out, however narrow its support.

Here are details. The root transform $`B(t)=\widehat b(t)`$ satisfies
```math
 B(t)=\dot\phi(t)-2\mathbb E\left[
 e^{it(\mu_a-H(U))}\dot\phi(tU)\phi(t(1-U))\right]
```
by differentiating the split equation. Thus $`|B(t)|\le Ct^2 e^{-c|t|}`$ and $`B(t)/t^2\to-(1-q)V'(a)/2`$. Write $`S_n=-\log p_n`$ along the mass-biased path, and define
```math
 R_t(s)=\sum_{n\ge1}\frac{\mathbb E[F_n(t)\mathbf1_{\{S_n\in ds\}}]}{ds},
 \qquad \widehat k(s,t)=e^s B(te^{-s})R_t(s).
 \tag{6}
```
For the first expression use the ordinary convolution integral over positive step lengths summing to $`s`$, with the factor $`F_n(t)`$ inserted. Formula (6) follows by differentiating one split at a time. At generation $`n`$ each node of mass $`p_n`$ is selected by the path with probability $`p_n`$, giving the factor $`e^s`$ in the sum of responses. The off-path siblings contribute exactly $`F_n(t)`$. The finite-cutoff differentiation above applies since $`h`$ has compact support. The interchange with Fourier inversion on any fixed compact range of $`s`$ follows from the exponential bound on $`B(te^{-s})`$ and the local integrability of $`R_0`$ proved next.

The step density and renewal density on the positive half-line are
```math
 d(s)=\frac{2e^{-(a+1)s}(1-e^{-s})^{a-1}}{\mathrm B(a,a)},
 \qquad u(s)=R_0(s)=\sum_{n\ge1}d^{*n}(s).
```
With $`\nu=\min(1,a)`$ we have $`d(s)\le C e^{-c s}s^{\nu-1}`$, so the beta integral gives
```math
 d^{*n}(s)\le
 \frac{(C\Gamma(\nu))^n}{\Gamma(n\nu)}e^{-c s}s^{n\nu-1}.
```
In particular $`u`$ is locally integrable up to zero and continuous at each positive $`s`$ by uniform convergence on compact positive intervals. Continuity of each convolution follows by rescaling its simplex to unit size and using the same integrable beta bound. Choose $`m`$ with $`m\nu>1`$. Then $`d^{*m}`$ is continuous through zero and directly Riemann integrable by the exponential envelope. The key renewal theorem applied to $`d^{*m}`$ gives $`u(s)\to1/\mu_a`$, since the finitely many initial convolution powers vanish at infinity.

We claim $`R_t(s)\to\phi(t)/\mu_a`$ for fixed $`t`$. Fix an integer $`m\ge1`$ and discard the first $`m`$ terms, each tending to zero. In all later terms replacing $`F_n`$ by $`F_m`$ gives
```math
 \mathbb E[F_m(t)u(s-S_m)\mathbf1_{\{S_m<s\}}]\longrightarrow
 \mathbb E[F_m(t)]/\mu_a.
```
Indeed for $`S_m\le s/2`$ use dominated convergence, and on the remainder use the exponential bound for $`d^{*m}`$ at large arguments and $`\int_0^{s/2}u(y)\,dy=O(1+s)`$. The error from the replacement is at most
```math
 C_t\sum_{j\ge m}\int_0^s e^{-r}d^{*j}(r)u(s-r)\,dr.
```
This follows by summing the earlier bound on $`|F_n-F_m|`$ over $`n>j`$. On $`r\le s/2`$ this is $`O_t(q^m/(1-q))`$ for large $`s`$. On $`r>s/2`$ it is $`O_t((1+s)e^{-s/2})`$ by boundedness of $`u(r)`$ there. Letting $`m`$ increase proves the claim.

For uniform Fourier domination use the positive measure on paths ending at $`s`$ obtained by summing their convolution integrals as in (6) without $`F_n`$. Its total mass is $`u(s)`$, bounded for $`s\ge2`$. The largest mass $`W=\max(p_n,s_1,\ldots,s_n)`$ has uniformly bounded inverse moments under these measures for $`s\ge2`$. Indeed $`W<\delta<1/(2m+2)`$ requires $`n>m`$ and $`1-B_i<2\delta`$ in the first $`m`$ steps, with $`S_m<\log2`$. The remaining paths contribute at most $`\sup_{y\ge2-\log 2}u(y)`$, so the measure of this event is $`O_m(\delta^{am})`$ as before. The largest mass gives exponential decay from $`B`$ or a sibling transform. Thus $`|e^s\widehat k(s,t)|`$ is bounded by $`Ct^2`$ times the integral of $`e^{-cW|t|}`$ under these measures, giving an integrable majorant against every power of $`|t|`$. Taking the pointwise limit in (6) and inverting proves (5).

For a finite upper limit $`T`$ the integral of the curvature response from $`s=0`$ through $`T`$, including the root, equals the full parameter derivative minus the derivative from subtrees of mass below $`e^{-T}`$. The latter tends to zero by (2). Thus the full derivative is the sum of the root contribution and the absolutely convergent integral over $`s>0`$. In particular, a nonpositive full derivative at a quadratic contact requires the initial part of this signed measure to outweigh a strictly positive tail.

## What this says about an earlier transition

At any positive left endpoint of the log-concave component containing 1, $`\partial_a L_a(x)\le0`$ at every contact by taking a right difference quotient. At a quadratic contact the contribution from masses above the cutoff must therefore be strictly negative for every sufficiently small cutoff, with magnitude at least the positive response in (2) times $`\epsilon+o(\epsilon)`$. The same conclusion applies at a right endpoint when the parameter derivative vanishes there. At the known transverse contact the full derivative is positive, so the part above the cutoff is eventually positive despite a negative root term. These sign constraints leave open the possibility of an earlier singularity.
