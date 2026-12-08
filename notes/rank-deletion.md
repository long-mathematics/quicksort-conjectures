# Deleting a competitor gives nested tests for log-concavity

**Research note · 8 December 2026.** Proposed proof awaiting independent review. In the [entropy rank experiment](entropy-ranks.md), changing the sample size also changes the head start and the tree depth. Here we take the derivative at zero head start for the limiting law. Deleting a competitor then gives an exact recursion. A failure at one size persists at every larger size.

## The gaps between ranks

Take the reflected entropy variable $`X=-Y_a`$, including the [endpoint law](beta-zero.md) at $`a=0`$. Write $`f,F,Q`$ for its density, distribution function and quantile, $`\ell=\log f`$, and
```math
 I(u)=f(Q(u)),\qquad I'(u)=\ell'(Q(u)),\qquad
 I''(u)=\frac{\ell''(Q(u))}{f(Q(u))}.
```
Set $`I(0)=I(1)=0`$. The equivalence of log-concavity of $`f`$ and concavity of $`I`$ is [Bobkov's Proposition A.1](https://www-users.cse.umn.edu/~bobko001/papers/1996_AOP_Extremal.pdf#page=11).

Among $`N=n+1`$ independent copies, give copy zero a head start $`h`$ and let $`\pi_{n,j}(h)`$ be the probability that exactly $`j`$ other copies are at most $`X_0+h`$. Define
```math
 R_{n,j}=(n+1)\pi_{n,j}'(0),\qquad
 g_{N,k}=R_{n,k}-R_{n,k-1}\quad(1\le k\le N-1).
```
Thus the gap from rank count $`j`$ to $`j+1`$ has index $`k=j+1`$. Write $`b_{N,k}(u)=\binom Nk u^k(1-u)^{N-k}`$.

**Rank identity.** For every interior index,
```math
 \boxed{\quad g_{N,k}
 =\int_0^1 b_{N,k}(u)\,[-I''(u)]\,du
 =-\int_0^1 b_{N,k}''(u) I(u)\,du .\quad}
 \tag{1}
```
In particular the second integral uses only density values and the distribution function, since $`I(u)\,du=f(x)^2\,dx`$ at $`u=F(x)`$.

**Proof.** Conditioning on the shifted value gives
```math
 \pi_{n,j}(h)=\int_{\mathbb R} b_{n,j}(F(x)) f(x-h)\,dx,
 \qquad R_{n,j}=-N\int_0^1 b_{n,j}(u)I'(u)\,du .
```
The derivative is justified by the integrable exponential decay of $`f'`$ from the [density estimates](split-shape.md#analyticity-and-strict-positivity) and [endpoint argument](beta-zero.md). In particular $`\int_0^1|I'|=\int_{\mathbb R}|f'|<\infty`$. Since $`b_{N,k}'=N(b_{n,k-1}-b_{n,k})`$, we have $`g_{N,k}=\int_0^1 b_{N,k}'I'`$.

For integration by parts, $`b_{N,k}'I`$ vanishes at the endpoints. Also $`I'`$ is nonincreasing near each endpoint by the [left](beta-left-zero.md) and [right](beta-right-curvature.md) tail signs. Integrability and this monotonicity give $`u|I'(u)|\to0`$ at zero and $`(1-u)|I'(u)|\to0`$ at one. Thus $`b_{N,k}I'`$ vanishes at both endpoints. Integrating first on closed interior intervals and then taking limits gives (1). The first integral converges absolutely because its integrand is nonnegative near the endpoints.

There is also a direct interpretation. For the ordered values of the $`n`$ competitors put $`d_k=\mathbb E f(X_{(k)})`$ and $`d_0=d_{n+1}=0`$. Since the probability of beating fewer than $`k`$ competitors is $`\mathbb E F(X_{(k)}-h)`$ for $`1\le k\le n`$, differentiation gives
```math
 g_{N,k}=N(2d_k-d_{k-1}-d_{k+1}).
```

## Deletion and a monotone limit

**Theorem.** Put $`[z]_+=\max(z,0)`$. For fixed $`a\ge0`$,
```math
 B_N(a)=\sum_{k=1}^{N-1}[-g_{N,k}]_+
 \quad\nearrow\quad A(a)=\int_{\mathbb R}[\ell''(x)]_+\,dx .
 \tag{2}
```
Convergence is uniform on each compact parameter interval including zero. Log-concavity is equivalent both to $`g_{N,k}\ge0`$ for all indices at all sizes and to strict positivity of all these gaps.

**Proof.** Delete one uniformly chosen competitor from a sample with $`n+1`$ competitors. If the count is $`j`$, it stays there with probability $`(n+1-j)/(n+1)`$. If it is $`j+1`$, it falls to $`j`$ with probability $`(j+1)/(n+1)`$. Differentiating the resulting identity gives
```math
 R_{n,j}=\frac{(n+1-j)R_{n+1,j}+(j+1)R_{n+1,j+1}}{n+2},
 \qquad
 g_{N,k}=\frac{(N+1-k)g_{N+1,k}+(k+1)g_{N+1,k+1}}{N+1}.
 \tag{3}
```
In the gap recursion all coefficients are positive. Summed down each column they give one for the interior columns and $`N/(N+1)`$ for the two edge columns. Taking negative parts and summing gives $`B_N\le B_{N+1}`$.

By (1), nonnegativity of the binomial kernels and $`\sum_{k=1}^{N-1}b_{N,k}\le1`$,
```math
 B_N\le\int_0^1[I''(u)]_+\,du=A(a).
```
For the reverse limiting inequality take any finite ordered set $`0<u_1<\cdots<u_m<1`$ and indices $`j_i/n\to u_i`$. Then $`R_{n,j_i}\to-I'(u_i)`$. Indeed $`N b_{n,j_i}`$ is a probability density concentrating at $`u_i`$, exponentially small uniformly off any fixed neighborhood by the binomial formula. The discarded contribution tends to zero by integrability of $`I'`$. The sum of all downward steps of the sequence $`R_{n,j}`$ dominates the sum of the downward steps along these indices. Thus
```math
 \liminf_N B_N\ge\sum_{i=1}^{m-1}[I'(u_{i+1})-I'(u_i)]_+ .
```
The supremum over partitions equals $`\int_0^1[I'']_+`$ by ordinary Riemann sums on compact interior intervals and passage to the endpoints. This proves (2).

The [uniform tail theorems](beta-right-curvature.md) confine all positive curvature to one compact spatial interval on each bounded parameter range. Joint continuity of the densities and their first two derivatives there, including [at zero](beta-zero.md), gives continuity of $`A`$. Each $`g_{N,k}`$ is continuous by the second integral in (1), since the quantiles converge at interior points under parameter convergence and the densities have a common upper bound. Dini's theorem now gives uniform convergence in (2).

If $`f`$ is log-concave, then $`-I''\ge0`$ and it is positive on some interval, since a positive integrable density on the line cannot have affine logarithm everywhere. Hence all gaps are strictly positive by (1). Conversely, nonnegativity of every gap gives $`A(a)=0`$ by (2), which forces log-concavity by continuity of $`\ell''`$.

## Upper bounds for the first failure

Use $`b_{\rm first}=\inf\{a>0:f_a\text{ fails log-concavity}\}`$ as in the [finite-tree test](entropy-ranks.md), with $`f_a`$ denoting the density of $`-Y_a`$. Let
```math
 c_N=\inf\left(\{13\}\cup
 \{0<a\le13:\min_{1\le k<N}g_{N,k}(a)\le0\}\right).
```
Every finite violation, even equality, witnesses failure by strict positivity in the log-concave case. By (3) at least one such violation persists at the next size. Conversely every failure gives a strictly negative gap at some finite size by (2). Since every parameter above the [local transition](beta-transition.md) fails, we obtain
```math
 c_N\searrow b_{\rm first}\le a_* .
```
No connectedness of the set of failing parameters is assumed. A lower bound on $`c_N`$ at a single size does not establish a lower bound on $`b_{\rm first}`$. Proving all the gap signs through $`a_*`$ remains necessary for this approach to the global conjecture.

## Where can an undetected failure occur?

For each finite $`A>0`$ there exist $`\delta,c>0`$ and $`N_0`$ such that uniformly for $`0\le a\le A`$,
```math
 g_{N,k}\ge\frac{c}{N+1}
 \qquad\big(N\ge N_0,\ \min(k,N-k)\le \delta N\big).
```
This assertion does not assume log-concavity. In particular a sequence of nonpositive gaps at increasing sizes cannot have rank fractions tending to zero or one.

Indeed $`-I''=-(\log f)''/f`$ is uniformly bounded below by a positive constant in the two spatial tails by the [right](beta-right-curvature.md) and [left](beta-left-zero.md) curvature estimates and exponential density decay. Here reflection exchanges the tails. By compactness and positivity the two tails contain fixed outer quantile intervals $`u<2\delta`$ and $`u>1-2\delta`$. On the intervening quantile interval $`-I''`$ has a common finite lower bound by continuity. In (1), $`(N+1)b_{N,k}`$ is a beta density with mean $`(k+1)/(N+2)`$ and variance at most $`1/(4(N+3))`$. Under the displayed rank restriction its mass on the intervening interval tends uniformly to zero by Chebyshev's inequality. This proves the bound.

For $`12\le a\le a_*`$ the [explicit comparison](rank-window.md) treats every rank through a billion observations and all ranks with $`\min(k,N-k)\ge\max(16,5\cdot10^{-12}N)`$ thereafter. Thus any failure at one of these parameters would force nonpositive gaps at arbitrarily large sizes with
```math
 \delta < \min(k,N-k)/N < 5\cdot10^{-12}.
```
The asymptotic tail arguments provide no numerical $`\delta`$ that would make this interval empty.
