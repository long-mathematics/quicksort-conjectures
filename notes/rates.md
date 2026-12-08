# A first correction to the Quicksort law and the minimal transport rates

**Paper 3 · 8 December 2026.** See the [standalone manuscript](../output/pdf/quicksort-convergence-rates.pdf) and [final audit](../audit/convergence-rates.md). The manuscript uses uniform jitter for Fourier inversion and an inductive coupling for the random scale.

**Proof draft, 7 December 2026.** The [second audit](../audit/transport.md) checks the assumptions and records corrections. Independent refereeing is still needed. The last two sections are important for the transport claim. Uniform convergence of distribution functions alone would not justify it.

## Question and proposed answer

Let $`C_n`$ count comparisons for ordinary randomized Quicksort on $`n`$ distinct keys, each pivot compared once to every other member of its subproblem. Write $`Y_n=(C_n-\mu_n)/n`$, $`\mu_n=2(n+1)H_n-4n`$, and let $`Z`$ have the limiting law with distribution function $`F`$ and density $`f`$. All logarithms are natural. Write $`W_p`$ for the infimum of $`\|X-Y\|_p`$ over couplings, also denoted $`d_p`$.

[Fill and Janson, revised text, p. 3](https://www.ams.jhu.edu/~fill/papers/quick_asy.pdf#page=4) guess the order $`(\log n)/n`$ for both $`W_p`$ and Kolmogorov distance. The [earlier arXiv text](https://arxiv.org/pdf/math/0105248) differs. [Neininger and Rüschendorf, Theorem 1.1](https://www.math.uni-frankfurt.de/~neiningr/quickrate.pdf) established that order for a variance-matched Zolotarev metric. [Bollobás, Fill and Riordan, Theorem 1](https://arxiv.org/pdf/1701.04365) established the uniform lattice local limit theorem, giving an absolute mass error $`O(n^{-19/18}\log n)`$. Their theorem suffices for the preliminary smoothing step. Section 3 also gives a direct proof of the needed Fourier decay. The [martingale residual](https://arxiv.org/abs/1207.4556) has a different scale from optimal transport.

**Proposed theorem.** Put $`r_n=(\log n)/n`$ and $`x_m=(m-\mu_n)/n`$. Uniformly over real $`x`$ and integers $`m`$, respectively,

```math
\Pr(Y_n\le x)=F(x)-r_n f'(x)+o(r_n),\qquad
n\Pr(C_n=m)=f(x_m)-r_n f''(x_m)+o(r_n).
```

In particular $`d_{\rm KS}(Y_n,Z)/r_n\to\|f'\|_\infty`$. For every fixed $`1\le p<\infty`$ the proposed limit is

```math
\lim_{n\to\infty}\frac{W_p(Y_n,Z)}{r_n}
=\left(\int_{\mathbb R}\left|\frac{f'(x)}{f(x)}\right|^p f(x)\,dx\right)^{1/p}\in(0,\infty).
```

### 1. Normalization, coupling and residual

Use $`N=n+1`$, $`M_N=(C_{N-1}-\mu_{N-1})/N`$, $`L_N=1+\log N`$ and $`s_N=L_N/N`$. Write $`\phi_N,\phi`$ for the characteristic functions of $`M_N,Z`$ with positive sign in the exponent. The limit satisfies

```math
Z\overset{d}{=}UZ_1+(1-U)Z_2+g(U),\qquad
g(u)=1+2u\log u+2(1-u)\log(1-u)
```

with independent copies and independent uniform $`U`$. We use the smooth strictly positive Schwartz density from [Fill and Janson](https://arxiv.org/abs/math/0005235). Thus $`\phi`$ too is Schwartz. At size $`N\ge2`$, choose $`j`$ uniformly in $`1,\ldots,N-1`$, set $`k=N-j`$, $`a=j/N`$, $`b=k/N`$. Then $`M_N`$ is distributed as

```math
aM_j+bM_k'+c_N(j),\qquad
c_N(j)=\frac{N-2+\mu_{j-1}+\mu_{k-1}-\mu_{N-1}}{N}=g(a)+O(1/N),
```

with independent children given the split. The uniform error follows by using $`\mu_{j-1}=2j\log j+(2\gamma-4)j+O(1)`$, including $`j=1`$.

For each $`N`$ there is a coupling $`Z=M_N+D_N`$ such that

```math
\mathbb E[D_N\mid M_N]=0,\qquad \|D_N\|_q=O_q(\sqrt{s_N})\quad(2\le q<\infty),\qquad
\mathbb E D_N^2=2\log N/N+O(1/N). \tag{1}
```

Here are details to specify the coupling. Grow a random binary search tree by inserting into a uniformly chosen external slot. Internal path length has the comparison-count law by the root split recurrence. With $`N`$ external slots the sum of their depths equals internal path length plus $`2(N-1)`$, by induction on insertions. If $`T_N`$ is the next insertion depth and $`\mathcal F_N`$ the current tree history, centering therefore gives

```math
M_{N+1}-M_N=\frac{T_N-\mathbb E[T_N\mid\mathcal F_N]}{N+1}.
```

The unconditional generating function of $`T_N`$ is $`\prod_{j=1}^{N-1}(1+2(z-1)/(j+1))`$. Indeed the sum of $`z^{\rm depth}`$ over slots increases by $`(2z-1)z^{T_N}`$, and one divides the expected sum by the new slot count. This is a sum-of-independent-Bernoullis law with mean $`O(L_N)`$. Its centered $`L^q`$ norm is $`O_q(\sqrt{L_N})`$, by expanding an even moment of order at least $`q`$ and discarding terms with singletons. Conditional centering costs at most a factor two. For successive martingale differences one has $`\|V+W\|_q^2\le\|V\|_q^2+(q-1)\|W\|_q^2`$ when $`V`$ is the preceding partial sum and $`W`$ the next difference. Indeed the first derivative at zero of $`(\mathbb E|V+tW|^q+\varepsilon)^{2/q}`$ vanishes by conditioning. Its second derivative is bounded above by $`2(q-1)\|W\|_q^2`$ by dropping the nonpositive term and using Hölder on $`\mathbb E|V+tW|^{q-2}W^2`$. Integrate on $`[0,1]`$ and let $`\varepsilon\downarrow0`$. Iteration bounds every finite tail from $`N`$ by

```math
C_q\left(\sum_{j\ge N}L_j/(j+1)^2\right)^{1/2}=O_q(\sqrt{s_N}).
```

This also proves convergence in each such space, with the known weak limit. Finally the martingale variance difference gives (1) using [Fill and Janson, (1.2)](https://arxiv.org/pdf/math/0105248#page=2) and $`\mathrm{Var}Z=7-2\pi^2/3`$.

### 2. First variation of the characteristic function

Write $`B_N(t)=(\phi_N(t)-\phi(t))/s_N`$. Conditional Taylor expansion using (1) gives, uniformly in $`N`$,

```math
|B_N(t)|\le C t^2,\qquad B_N(t)=t^2\mathbb E D_N^2/(2s_N)+O(|t|^3).
```

For the second assertion use $`\mathbb E|M_N|D_N^2=O(s_N)`$ by Cauchy–Schwarz. We claim $`B_N(t)\to t^2\phi(t)`$ for each fixed $`t`$.

Let $`R_N(t)`$ be the average of $`e^{it c_N(j)}\phi(at)\phi(bt)`$ minus $`\phi(t)`$. For every fixed $`h\ge0`$,

```math
|R_N(t)|\le C_h N^{-1}(1+|t|)^{-h}. \tag{2}
```

Replacing the toll by $`g(a)`$ costs at most $`C|t|/N`$ times a rapidly decreasing bound, since one of $`a,b`$ is at least $`1/2`$. The remaining quadrature error is bounded by $`O(1/N)`$ times the supremum and total variation of the integrand on $`[0,1]`$. Differentiate the integrand in the split variable, using $`\int_0^1|g'|<\infty`$ and rapid decay of both $`\phi`$ and $`\phi'`$ on the larger argument. This proves (2).

The exact difference recurrence is

```math
B_N(t)=R_N(t)/s_N+\mathbb E_j e^{it c_N(j)}
\left[\frac{L_j}{aL_N}B_j(at)\phi_k(bt)+\frac{L_k}{bL_N}\phi(at)B_k(bt)\right]. \tag{3}
```

Insert $`t^2\phi(t)`$ as a candidate on both sides. The residual tends to zero for fixed $`t`$, by coupling $`j=1+\lfloor(N-1)U\rfloor`$, using $`L_j/L_N,L_k/L_N\to1`$, the fixed-point equation and domination by $`t^2(a+b)`$. The term (2) vanishes after division by $`s_N`$. To justify variable arguments in taking limits, $`B_N`$ is equicontinuous on compacts. Indeed differentiate the characteristic functions, expand $`e^{itD_N}`$ to first order in the term multiplied by $`M_N`$ and to order zero in the term multiplied by $`D_N`$. The conditional means vanish and the remaining terms are bounded by $`C_T(\mathbb E|M_N|D_N^2+\mathbb E D_N^2)`$ for $`|t|\le T`$ before division.

For $`t\ne0`$ set $`H(t)=\limsup_N |B_N(t)/t^2-\phi(t)|`$ and set $`H(0)=0`$. It is bounded and tends to zero at zero by (1) and the expansion above. Subtract the candidate in (3). After dividing by $`t^2`$, the error contributions carry respective coefficients $`aL_j/L_N\le a`$ and $`bL_k/L_N\le b`$ in modulus. For each fixed $`0<U<1`$ the two child indices go to infinity and their arguments converge to nonzero limits, so equicontinuity permits their replacement by $`Ut,(1-U)t`$ before taking a limsup. Reverse Fatou with the bounded majorant yields

```math
H(t)\le 2\int_0^1 uH(ut)\,du.
```

Iteration evaluates the upper bound at $`t`$ times a product of independent variables of density $`2u`$ on $`(0,1)`$. The product goes to zero almost surely, so bounded convergence proves the claim.

### 3. A uniform Fourier bound on the fundamental interval

We show for each $`h`$ that $`|\phi_N(t)|+|B_N(t)|\le C_h(1+|t|)^{-h}`$ on $`|t|\le\pi N`$.

At each split $`|at|\le\pi j`$ and $`|bt|\le\pi k`$, so every child argument lies in its own fundamental interval. Here is a direct way to rule out large Fourier peaks without assuming the local limit theorem.

**Initial frequency band.** Fix $`A=4\pi`$. There is $`\rho<1`$ with $`|\phi_N(t)|\le\rho`$ whenever $`A\le|t|\le2A`$ and $`|t|\le\pi N`$. Indeed (1) gives uniform convergence on this fixed band, and $`|\phi(t)|<1`$ there because $`Z`$ has a density. For each remaining size with a nonempty band we have $`N\ge4`$. The support of $`C_3`$ contains 2 and 3, and the event of an extreme root pivot propagates a consecutive pair of possible costs to every larger size. Thus modulus one requires $`t/N\in2\pi\mathbb Z`$, impossible on the indicated band. Take a maximum over the finitely many remaining compact sets.

**Propagation and decay.** By induction on size the same bound holds on $`A\le |t|\le\pi N`$. Indeed above $`2A`$ the larger child is evaluated at magnitude at least $`A`$ and the other factor has modulus at most one. Put

```math
D(R)=\sup_{N,\ R\le |t|\le\pi N}|\phi_N(t)|.
```

For $`R>2A`$ the fraction of splits at which the smaller argument has magnitude less than $`A`$ is at most $`4A/R`$, by counting integers $`j`$ at each end. The finite recurrence therefore gives

```math
D(R)\le D(R/2)(\rho+4A/R).
```

The nonincreasing function $`D`$ has a limit bounded by $`\rho`$ times itself, hence zero. This is the uniform decay needed below. For an independent route, the published lattice theorem gives $`L^1`$ convergence of the density after adding uniform jitter of radius $`1/(2N)`$ by Scheffé's lemma. The corresponding sinc multiplier is bounded below by $`2/\pi`$ on the fundamental interval.

For any specified $`h`$, maximize $`(1+|t|)^h|\phi_N(t)|`$ over sizes up to a finite cutoff and their fundamental intervals. For $`|t|`$ large use the finite recurrence and bound the larger child by $`2^h`$ times that maximum after weighting. The average modulus of the smaller child tends uniformly to zero. For any large fixed $`T`$, the fraction with $`\min(a,b)|t|<T`$ is at most $`4T/|t|`$ and on the complement the bound is $`D(T)`$. Choose a threshold so the coefficient of the maximum is below $`1/2`$. Bounded arguments give a cutoff-independent constant. This proves the claim for $`\phi_N`$.

For $`B_N`$ use the same finite maximum in (3). The terms where the $`B`$ argument is at least $`|t|/2`$ cost at most $`2^{h+2}`$ times the maximum times the average of $`\max(|\phi_m(v)|,|\phi(v)|)`$, where $`m=\min(j,k)`$ and $`v=mt/N`$. This allows both terms at an exact tie. The average again tends uniformly to zero. Where the $`B`$ argument is smaller, use $`|B_j(at)|/a\le Ca t^2`$ or its counterpart. The other factor has arbitrarily rapid decay at the larger argument. Equation (2) bounds the forcing term. This proves the second assertion.

### 4. Inversion

Extend $`B_N`$ by zero outside the fundamental interval. Parts 2–3 give convergence to $`t^2\phi(t)`$ in $`L^1(dt)`$ and $`L^1(dt/|t|)`$. Fourier inversion on the lattice now gives the mass formula at scale $`N`$, since the omitted tail of $`\phi`$ is negligible even after division by $`s_N`$. The inverse transform of $`t^2\phi`$ is $`-f''`$.

For the distribution function compare $`M_N`$ with $`f-s_N f''`$ as a signed density of mass one. Esseen smoothing with cutoff $`\pi N`$ bounds the uniform difference by a constant times the Fourier difference integrated against $`dt/|t|`$ there, plus $`O(1/N)`$ since the comparison density is uniformly bounded. To see why signed densities are allowed, convolve the CDF difference with a probability kernel of bandwidth $`\pi N`$ obtained by scaling a normalized fourth power of a sinc. At a point of near maximum absolute difference shift the kernel center by $`A/N`$ in the direction of the sign. On the interval from the point to distance $`2A/N`$ in that direction monotonicity of the true CDF loses at most $`2A\|f-s_N f''\|_\infty/N`$. Choose fixed $`A`$ so the interval has kernel mass above $`3/4`$. Outside, bound the loss by twice the sup norm and absorb. The primitive difference is integrable by equality of total masses and finite first absolute moments. Away from zero its transform is the transform of the measure difference divided by $`-it`$. Fourier inversion after convolution thus gives the stated integral bound. This proves the CDF expansion. Changing back to $`n`$ costs $`O(1/n)`$ for scaling the smooth terms, since $`f`$ is Schwartz, and $`s_N/r_n\to1`$.

The argument so far gives the Kolmogorov result. A separate uniform moment estimate for quantile displacements is needed for $`W_p`$.

### 5. Smoothing a centered perturbation

Fix $`1\le p<\infty`$ and set $`m=\lceil p\rceil+2`$. Let $`S`$ have density $`h(x)=c_m(1-x^2)_+^m`$, normalized to have mass one. The choice of exponent is fixed throughout. A constant uniform over arbitrarily concentrated bumps would be false, as the [audit counterexample](../audit/transport.md) shows. For a centered random variable $`D\in L^{2p}`$ independent of $`S`$ we claim

```math
W_p(S,S+D)\le C_p\|D\|_{2p}^2. \tag{4}
```

First suppose $`|D|\le1/2`$. Let $`G`$ be the CDF of $`S`$. For $`|d|\le1/2`$ write $`A_d(x)=G(x-d)-G(x)+dh(x)`$. Along the segment from $`x`$ to $`x-d`$, the maximum of $`h`$ is at most a fixed multiple of $`h(x)+h(x-d)`$, by monotonicity on each side of zero and the positive lower bound on $`[-1/2,1/2]`$ for segments crossing zero. Since $`|h'|\le C_m h^{1-1/m}`$, Taylor's formula gives

```math
\int\frac{|A_d(x)|^p}{(h(x)+h(x-d))^{p-1}}\,dx\le C_p |d|^{2p}
```

with zero on simultaneous zeros. Indeed the remaining power of the density sum is $`1-p/m>0`$ and the support is bounded. Put $`h_1(x)=\mathbb E h(x-D)`$ and $`G_1(x)=\mathbb E G(x-D)`$. Since $`G_1-G=\mathbb E A_D`$, weighted Hölder (the triangle inequality for $`p=1`$) gives the same bound with numerator $`|G_1-G|^p`$, denominator $`(h+h_1)^{p-1}`$ and right side $`C_p\mathbb E|D|^{2p}`$.

Interpolate by $`G_v=(1-v)G+vG_1`$. Its quantile has derivative in $`v`$ given by $`(G-G_1)/h_v`$ evaluated at the quantile, where $`h_v=G_v'`$. For $`0<v<1`$ the density is positive throughout the interior of its support, since all shifted open intervals overlap the central one. By change of variables its derivative's $`L^p(0,1)`$ norm in the quantile parameter is at most

```math
C_p\|D\|_{2p}^2\min(v,1-v)^{-(1-1/p)}.
```

Integrating this bound by Minkowski proves (4), using continuity of the bounded quantiles at the endpoints almost everywhere. For general $`D`$ replace it by $`D'=D\mathbf1_{|D|\le1/4}-\mathbb E[D\mathbf1_{|D|\le1/4}]`$. Then $`\|D'\|_{2p}\le2\|D\|_{2p}`$ and $`\|D-D'\|_p\le8\|D\|_{2p}^2`$, which proves (4). By scaling, a bump of radius $`r`$ costs $`C_p\|D\|_{2p}^2/r`$. Conditional use given $`X`$ works whenever $`\mathbb E[D\mid X]=0`$ and $`S`$ is independent of the pair. Mix the conditional couplings, taking $`p`$-th powers before averaging. They can be chosen measurably by taking quantiles of the conditional laws via infima over rational thresholds with a common fresh uniform random variable.

### 6. Extracting a smooth component at a random scale

For every $`N`$ we can couple $`M_N`$ within $`C_p/N`$ almost surely of a mixture of translates of $`rS`$ with $`\mathbb E r^{-p}\le C_p`$, uniformly in $`N`$. The following construction explains why a single lattice rounding error suffices.

Choose $`\epsilon>0`$ so that $`2^p\epsilon<1`$. For any sufficiently small $`\eta>0`$, there is a finite mixture of translates and dilates of $`h`$ of total mass at least $`1-\eta`$ **dominated by** $`f`$ (a subprobability mixture). Indeed truncate $`f`$ using a continuous cutoff of compact support, shrink it by a factor slightly below one, then convolve with a sufficiently narrow bump and approximate the convolution uniformly by a finite positive Riemann sum. All supports lie in a fixed compact interval on which $`f`$ has a positive minimum, so the construction can retain a strict uniform margin there. Here and below $`m`$ denotes child size, with the bump exponent already fixed. Add independent uniform jitter of radius $`1/(2m)`$ to $`M_m`$. Its density on the half-open cell centered at $`(i-\mu_{m-1})/m`$ is $`m\Pr(C_{m-1}=i)`$. The lattice formula of §4, or just the published qualitative local limit, gives uniform convergence to $`f`$ on the compact interval. Hence the same subdensity is dominated by every jittered density for $`m\ge m_0`$. The finitely many radii have a positive minimum $`r_0`$.

Start with size $`N`$ and follow the larger child at every split. At current size $`l`$ try the smaller child of size $`m`$ only when $`m\ge\delta l`$ and $`m\ge m_0`$. If tried, generate its jittered variable from that subdensity or the complementary density, and recover the exact lattice child by rounding to the nearest point of the shifted lattice $`(\mathbb Z-\mu_{m-1})/m`$. On a skipped attempt draw the smaller child directly from its exact law and continue along the larger child. Success means drawing from the subdensity. On failure discard the jitter, retain the rounded child and continue down the larger child, which is still fresh and independent. Choose $`\eta,\delta`$ small and then the stop threshold $`l_0`$ large, so that for $`l\ge l_0`$ the conditional probability of failure including skipped attempts is at most $`\epsilon`$ (the skipped fraction is at most $`4\delta`$ once $`\delta l\ge m_0`$).

On success keep the unrounded child for the approximation and generate the rest of the exact tree independently. After $`i`$ failed splits its radius in parent units is at least $`r_0\delta 2^{-i}`$ and the rounding error is at most $`1/(2N)`$, since the path weights telescope. When $`l<l_0`$ stop and add a fresh independent bump of radius $`1/N`$ to the exact result. In this case $`N<l_0 2^i`$. In both cases, conditional on the split history, mixture label and all other summands (excluding the rounded value of the successful child), the component has the specified bump law. The desired inverse moment follows by summing $`C_p\sum_{i\ge0}2^{ip}\epsilon^i`$. No additional jitter accumulates at failed trials.

Combining with (4), for a pair $`(X,D)\in L^p\times L^{2p}`$ independent of $`M_N`$ with $`\mathbb E[D\mid X]=0`$ and any $`b>0`$,

```math
W_p(X+b M_N,X+D+b M_N)
\le C_p\left(\frac{b}{N}+\frac{\|D\|_{2p}^2}{b}\right). \tag{5}
```

Realize the whole construction independently of $`(X,D)`$, at total approximation cost at most $`2b/N`$ across the two sides. Given $`X`$ and a mixture translation and radius $`r`$, (4) bounds the $`p`$-th power of the conditional coupling cost by $`C_p (br)^{-p}\mathbb E[|D|^{2p}\mid X]`$. Averaging factors the inverse moment from the conditional noise moment by independence. Passing to the limit in (5) gives the same estimate for $`Z`$ without the first term, by (1).

### 7. Transport recursion and the constant

At a fixed root split relabel so $`j\le k`$. First replace $`aM_j`$ by $`aZ_1`$ with $`bM_k'`$ as smoothing variable. By (1) and (5) this costs at most $`C_p(1/N+a^2s_j/b)\le C_p s_N`$. Next, if $`a\ge\delta`$ for a fixed $`0<\delta<1/8`$, replace $`bM_k'`$ by $`bZ_2`$ with $`aZ_1`$ as smoothing variable. The cost is at most $`C_{p,\delta}s_N`$ by (5) for the limit. If $`a<\delta`$, simply use the optimal coupling for the larger child, costing $`b W_p(M_k,Z)`$. The probability of this case is at most $`4\delta`$. Finally the two-limit-child discrete mixture with finite toll is within $`O_p(s_N)`$ in $`W_p`$ of $`Z`$. Couple the original oriented split with $`U`$ as in part 2, using identical limit children. The coefficient error is $`O(1/N)`$, and the modulus of continuity of $`g`$ over intervals of length $`O(1/N)`$ is $`O(s_N)`$.

Writing $`A_N=W_p(M_N,Z)/s_N`$ and mixing the conditional costs in $`L^p`$ gives

```math
A_N\le C_{p,\delta}+(4\delta)^{1/p}\max_{k < N} A_k,
```

because $`b s_k/s_N=L_k/L_N\le1`$. Thus $`\sup_N A_N<\infty`$ for every fixed finite $`p`$. The scale change to $`Y_n`$ adds only $`O_p(1/n)`$ in transport (here the subscript indicates dependence of the constant on $`p`$).

Finally at each fixed $`0<u<1`$, write $`x=F^{-1}(u)`$. Part 4 at $`x+r_n y`$ gives $`u+r_n(y f(x)-f'(x))+o(r_n)`$. Bracketing on either side of $`y=f'(x)/f(x)`$ shows that the quantile displacement divided by $`r_n`$ tends to this value. For a uniform quantile parameter, monotone coupling is optimal in dimension one. The uniform bound just proved at exponent $`2p`$ gives uniform integrability of the $`p`$-th powers. This proves the asserted constant, finite by the same bound and positive because $`f`$ is nonconstant.

## Checks and limits

The sign of the correction agrees with the exact variance deficit $`2(\log n)/n+O(1/n)`$ since $`\int x^2 f''(x)\,dx=2`$. The argument gives no uniform relative error in the extreme tails and no bound uniform as $`p`$ grows. The smoothing construction needs a qualitative local limit and positivity on compact sets. Sections 1–4 prove the needed approximation before any transport estimate beyond the basic martingale bound. The independent published local theorem would also suffice.
