# Log-concavity from one rank in a collection of finite trees

**Research note · 8 December 2026.** Proposed proof awaiting independent review. The test below uses only comparisons of leaf entropies. It gives a sequence converging to the first failure parameter without assuming a single transition. Computing the probabilities can be very expensive.

The [explicit bounds](rank-window.md) verify the count inequalities on a range of sizes. [Deletion](rank-deletion.md) gives a nested version, [conditioning](rank-conditioning.md) explains cancellation at the threshold, and the [parameter argument](parameter-count.md) bounds the convergence rate if the first failure parameter is positive.

## The experiment

Start with mass one. At each vertex split the mass in proportions $`U,1-U`$ using independent $`U\sim\operatorname{Beta}(a,a)`$. At depth $`d`$ let
```math
 H_d=-\sum_{|v|=d}P_v\log P_v
```
be the entropy of the leaf masses. For $`n\ge2`$, take $`n+1`$ independent trees of depth $`d=n^2`$. Give tree zero a head start of $`1/n`$ and count how many competitors it beats,
```math
 J_n=\#\{1\le i\le n:H_d^{(i)}\le H_d^{(0)}+1/n\},
 \qquad p_{n,j}(a)=\Pr_a(J_n=j).
```
Without the head start the ranks are uniform. Indeed $`H_d`$ has no atoms, as can be seen by conditioning on all splits except one in the last generation.

**Theorem 1.** For each fixed $`a>0`$ the limiting density is log-concave if and only if
```math
 \boxed{\quad p_{n,0}(a)<p_{n,1}(a)<\cdots<p_{n,n}(a)
 \quad\text{for all sufficiently large }n.\quad}
```
Equivalently, it suffices that the probabilities be nondecreasing for infinitely many $`n`$. For fixed $`a`$ one may even take depth $`n`$. If log-concavity fails, some pair of ranks is in strictly decreasing order for every sufficiently large $`n`$.

**Theorem 2.** At each $`n`$ test the grid $`a=k/n`$ for $`1\le k\le13n`$, using depth $`n^2`$. Let $`b_n`$ be the smallest grid point with a strict decrease between consecutive rank probabilities, taking $`b_n=13`$ if there is none. Then
```math
 \boxed{\quad b_n\longrightarrow b_{\rm first}
 :=\inf\{a>0:\text{the limiting density at }a\text{ fails log-concavity}\}.\quad}
```
In particular the full conjecture is equivalent to $`b_n\to a_*`$, with $`a_*`$ the [certified local transition](beta-transition.md). Indeed every larger parameter fails. A failure at $`a_*`$ would persist to its left by continuity. This result makes no claim that $`b_n`$ is monotone or that a single finite grid certifies anything about the limit.

**Equivalent counting problem.** Sort the unmodified entropies as $`E_0<\cdots<E_n`$. At each rank $`k`$ count the earlier values within $`1/n`$ of it,
```math
 C_k=\#\{i<k:E_i+1/n\ge E_k\},\qquad C_0=C_{n+1}=0.
```
Then
```math
 (n+1)p_{n,j}=1+\mathbb E C_j-\mathbb E C_{j+1}.
```
Indeed, conditional on the sorted list, tree zero has a uniform original rank. Exactly $`k-C_k`$ choices finish below rank $`k`$. Subtract consecutive cumulative counts. Thus the desired ordering says simply that the expected counts $`\mathbb E C_k`$ are strictly concave in $`k`$. A head start by itself only gives $`C_k\ge0`$.

## Why a head start tests curvature

First use independent copies of a variable $`X`$ with positive smooth density $`f`$ on the line, distribution function $`F`$, quantile $`Q`$ and score $`\ell'=(\log f)'`$. Write $`\pi_{n,j}`$ for the rank probabilities when $`X_0`$ receives the head start $`h=1/n`$. The variable $`F(X_0+h)`$ has density
```math
 \rho_h(u)=\frac{f(Q(u)-h)}{f(Q(u))},\qquad 0<u<1.
```
Given this variable, the rank count is binomial. Hence for the ordered values $`U_{(1)},\ldots,U_{(n+1)}`$ of $`n+1`$ independent uniform variables,
```math
 (n+1)\pi_{n,j}
  =\mathbb E\,\rho_h(U_{(j+1)}).
 \tag{1}
```
With $`x=Q(u)`$,
```math
 \rho_h'(u)=\frac{\rho_h(u)}{f(x)}
        \big[\ell'(x-h)-\ell'(x)\big].
 \tag{2}
```
Thus log-concavity gives increasing rank probabilities immediately. This is the translation comparison behind [Bobkov, Proposition A.1, pp. 45–46](https://www-users.cse.umn.edu/~bobko001/papers/1996_AOP_Extremal.pdf#page=11), applied to a random rank. Here and below nondecreasing is enough for the weak inequality.

There is also a precise converse. For $`j/n\to u\in(0,1)`$,
```math
 n^2\left(\pi_{n,j}-\frac1{n+1}\right)\longrightarrow -\ell'(Q(u)).
 \tag{3}
```
Indeed $`n(\rho_{1/n}-1)\to-\ell'\circ Q`$ uniformly on closed interior intervals. The order statistic in (1) concentrates at $`u`$. Outside any fixed neighborhood of $`u`$ its beta density is exponentially small up to a factor $`n+1`$, by the binomial formula and the strict maximum of $`u\log v+(1-u)\log(1-v)`$ at $`v=u`$. This controls the discarded expectation even for unbounded $`\rho_h`$ because $`\int_0^1\rho_h=1`$.

If $`\ell'`$ increases between two points, choose ranks approaching their quantiles. Formula (3) gives a decrease of order $`n^{-2}`$ between these ranks, hence a decrease of at least $`c n^{-3}`$ somewhere between consecutive ranks. All these estimates persist along a sequence of laws converging with their densities and first two derivatives locally uniformly to a positive smooth density. The quantiles then converge locally uniformly too, by convergence of the distribution functions and strict increase of the limit.

## Why finite trees suffice

Use the reflected entropy normalization $`X=-Y_a=-\mu_a X_a`$ where $`\mu_a`$ is the expected entropy of a single split and $`X_a`$ is the centered path-length limit. Reflection and rescaling preserve log-concavity. The entropy chain rule gives
```math
 H_d-d\mu_a=\sum_{|v|<d}P_v\,[H(U_v)-\mu_a],
 \qquad H(u)=-u\log u-(1-u)\log(1-u).
```
This is the depth truncation of $`X`$ under the [split recursion](beta-zero.md). The same centering cancels from every comparison. Attaching independent copies of the centered limit at the leaves couples the truncation and $`X`$ with mean squared error
```math
 \sigma_a^2 q_a^d,\qquad
 \sigma_a^2=\operatorname{Var}(X),\qquad
 q_a=\mathbb E[U^2+(1-U)^2]=\frac{a+1}{2a+1}.
```
For any $`\epsilon>0`$ the two counts agree unless some copy has error exceeding $`\epsilon`$ or some true competitor is within $`2\epsilon`$ of the shifted true value. The union bound gives
```math
 \max_j |p_{n,j}-\pi_{n,j}|
 \le (n+1)\sigma_a^2 q_a^d/\epsilon^2+4n\|f\|_\infty\epsilon
 =O(nq_a^{d/3})\qquad(\epsilon=q_a^{d/3}).
 \tag{4}
```
The constants are uniform on $`0<a\le13`$. We use the [positive-parameter regularity](split-shape.md#analyticity-and-strict-positivity) and [convergence through zero](beta-zero.md), including continuity of densities and derivatives on compact sets, analyticity, positivity, and bounded variances and densities. These facts also hold after reflection. For fixed $`a`$, depth $`n`$ gives exponential accuracy. On the grid, $`q_a\le1-1/(n+2)`$, so depth $`n^2`$ gives exponential accuracy uniformly. This proves the failure direction using (3).

**Strict gaps on the log-concave side.** We give the argument also for sequences of log-concave parameters $`a_n\to a\in[0,13]`$. The limiting density is log-concave by continuity. Its log curvature is strictly negative somewhere in every open interval, because analyticity forbids an affine segment of the log density of an everywhere positive integrable law.

Pass to any subsequence along which $`j/n\to p\in[0,1]`$. For any $`\eta>0`$, choose a closed interval $`I`$ of positive length in $`(0,1)`$ arbitrarily close to $`p`$ on which the limiting log curvature at the quantiles is strictly negative and
```math
 D(p\Vert v)=p\log(p/v)+(1-p)\log((1-p)/(1-v))<\eta/2,\qquad v\in I .
```
Use $`0\log0=0`$. This works also for $`p=0,1`$. By (2), $`\rho_{1/n}'\ge c_I/n`$ on $`I`$ for the corresponding laws for all large $`n`$, and it is nonnegative everywhere. By (1), integrating the derivative over the gap between two adjacent order statistics gives
```math
 \pi_{n,j+1}-\pi_{n,j}
 \ \ge\ \frac{c_I}{n(n+1)}
 \int_I\Pr\{\operatorname{Bin}(n+1,v)=j+1\}\,dv
 \ \ge\ \frac{c_I |I|e^{-(n+1)\eta}}{n(n+1)(n+2)} .
```
For the last inequality put $`p_n=(j+1)/(n+1)`$. The binomial mass at $`j+1`$ with success probability $`p_n`$ is maximal and at least $`1/(n+2)`$. Changing the probability to $`v`$ multiplies it by $`e^{-(n+1)D(p_n\Vert v)}`$. The divergence converges uniformly on $`I`$.

Taking $`\eta`$ smaller than the exponential rate in (4) proves strict ordering for the finite trees. If any gaps failed along a subsequence one could extract convergent parameters and rank fractions as above, giving a contradiction. This proves Theorem 1 and excludes all false decreases at log-concave grid parameters for all sufficiently large $`n`$.

Finally, any failing parameter in $`(0,13)`$ is approximated by grid parameters for which (3) and (4) detect a decrease for all sufficiently large $`n`$. Such parameters exist by the transition proof. This gives $`\limsup b_n\le b_{\rm first}`$, and exclusion of false decreases gives $`\liminf b_n\ge b_{\rm first}`$, proving Theorem 2.

## How much does the rank sequence decrease?

For the beta laws there is an exact numerical measure of the obstruction. With $`[z]_+=\max(z,0)`$, define
```math
 A_n(a)=n^2\sum_{j=0}^{n-1}[p_{n,j}(a)-p_{n,j+1}(a)]_+ .
```
Then
```math
 \boxed{\qquad A_n(a)\ \longrightarrow\
 A(a)=\int_{\mathbb R}[(\log f_a)''(x)]_+\,dx ,\qquad}
 \tag{5}
```
where $`f_a`$ is the density of $`-Y_a`$ (reflection leaves this integral unchanged). Convergence is uniform on the grids in Theorem 2. Hence the maximum of $`A_n`$ over grid points up to any fixed $`0<b\le13`$ converges to $`\max_{0\le a\le b} A(a)`$, with $`A(0)`$ defined using the endpoint law. The conjecture for $`b=a_*`$ is equivalent to this maximum tending to zero.

**Proof.** The [left](beta-left-zero.md) and [right](beta-right-curvature.md) tail results confine all positive log curvature to a common compact interval through parameter zero. Thus $`A`$ is continuous. It suffices to prove (5) along any convergent sequence of grid parameters, with the limiting density on the right. By (4) replacing $`p`$ by $`\pi`$ costs $`O(n^4 q_a^{n^2/3})=o(1)`$.

For a lower bound take any finite ordered set of interior quantiles and the ranks approaching them. The sum of positive drops along the full sequence dominates the sum along this subsequence. By (3), after scaling by $`n^2`$ the latter tends to the sum of positive increases of $`\ell'`$ at the selected quantiles. Its supremum over all partitions is the integral of $`[\ell'']_+`$ by the fundamental theorem of calculus and Riemann sums.

For an upper bound use (1) with the **same** uniform sample for every rank. By convexity of the positive part, the sum of drops in the expectations is bounded by the expected sum of drops in the sample, at most the total downward variation of $`\rho_h`$. Changing variables in (2) therefore gives
```math
 n^2\sum_j[\pi_{n,j}-\pi_{n,j+1}]_+
 \le \frac{n^2}{n+1}\int_{\mathbb R}
 \frac{f_a(x-h)}{f_a(x)}
 [\ell_a'(x)-\ell_a'(x-h)]_+\,dx .
```
The integrand vanishes off a fixed compact interval by the tail signs. There the ratio tends uniformly to one and the score difference divided by $`h`$ tends uniformly to the limiting log curvature. This proves (5).

## What happens at the candidate threshold?

There is a local asymptotic formula that does not assume global log-concavity. Use the reflected entropy coordinates of this note and let $`x_c=-x_*/48`$ correspond to the [known contact](beta-transition.md). Put $`u_c=F_{a_*}(x_c)`$. For $`j=nu_c+O(1)`$,
```math
 n^4\big(p_{n,j+1}(a_*)-p_{n,j}(a_*)\big)
 \ \longrightarrow\
 \frac{-u_c(1-u_c)\,\ell_{a_*}^{(4)}(x_c)}{2f_{a_*}(x_c)^3}>0 .
```
The leading gap of order $`n^{-3}`$ present at ordinary points of strictly negative log curvature vanishes here. The next term still has the correct sign.

Indeed, for ranks with $`j/n\to u`$ interior, smoothly cut off $`\rho_h`$ outside a fixed neighborhood of $`u`$, leaving it unchanged on a smaller neighborhood. This changes (1) by an exponentially small amount. Integrating the gap in (1) or integrating a beta density by parts gives
```math
 \pi_{n,j+1}-\pi_{n,j}
 =\frac{\mathbb E\,\rho_h'(B)}{(n+1)(n+2)}+O(e^{-c n}),
 \qquad B\sim\operatorname{Beta}(j+2,n-j+1),
```
where the derivative in this formula is of the cut-off function. Locally,
```math
 \rho_h' = h\,G + \tfrac12 h^2\,[(f''/f)\circ Q]' + O(h^3),
 \qquad G=-(\ell''/f)\circ Q .
```
This gives $`n^3(\pi_{n,j+1}-\pi_{n,j})\to G(u)`$. At $`u_c`$, $`G=G'=0`$, $`G''=-\ell^{(4)}(x_c)/f(x_c)^3`$ and the coefficient of $`h^2`$ vanishes since $`f''/f=\ell''+(\ell')^2`$. For $`j=nu_c+O(1)`$ the beta mean is $`u_c+O(1/n)`$ and its variance is asymptotic to $`u_c(1-u_c)/n`$. Taylor expansion of $`G`$ now gives the stated limit, using exponential concentration outside any fixed neighborhood to control the remainder. Equation (4) transfers it to the trees.

**A one-sided rate for the grid.** Write $`L(a,x)=(\log f_a)''(x)`$, $`A=\partial_a L(a_*,x_c)>0`$, $`B=-\partial_x^2 L(a_*,x_c)>0`$ and $`f_c=f_{a_*}(x_c)`$. These signs follow from the [transition proof](beta-transition.md) after reflection and scaling. For $`n(a_n-a_*)\to\lambda`$ and $`j=nF_{a_n}(x_c)+O(1)`$ the same calculation gives
```math
 n^4(p_{n,j+1}(a_n)-p_{n,j}(a_n))
 \longrightarrow -\frac{\lambda A}{f_c}+
 \frac{B u_c(1-u_c)}{2f_c^3}.
```
Indeed the expansion is uniform near the contact by [joint regularity and parameter differentiation](gaussian-criterion.md#a-two-variable-test-for-the-entire-parameter-range). At $`F_{a_n}(x_c)`$ the value of $`G`$ is now $`-\lambda A/(nf_c)+o(1/n)`$, its first derivative tends to zero, and its second derivative has the previous limit. The first derivative multiplies a mean displacement of order $`1/n`$.

Take the first grid point at or above $`a_*+(C+\epsilon)/n`$, for $`C=B u_c(1-u_c)/(2A f_c^2)`$ and any $`\epsilon>0`$. Along any subsequence the scaled offsets have a further limit in $`[C+\epsilon,C+\epsilon+1]`$, giving a strict drop there eventually. Thus
```math
 \limsup_{n\to\infty}n(b_n-a_*)\le C+1.
```
This only bounds how far the grid can overshoot the known local transition. It cannot exclude an earlier failure.

## Scope

The fixed-parameter rank equivalence with depth $`n`$ works for any fixed finite-arity conservative split with nonconstant entropy and the [stated density regularity](split-shape.md). Use $`q=\mathbb E\sum_i V_i^2<1`$ in (4). Define ranks by the displayed weak inequality even if finite samples can tie. The beta-specific inputs for the stronger assertions are the uniform bounds through zero, the explicit grid contraction, the tail signs for (5), and the local contact calculation.

The open step is to prove the ordering directly from the split law. Giving a head start always improves the rank in stochastic order. It does not automatically make the individual rank probabilities increase.
