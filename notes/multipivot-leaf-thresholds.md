# The pivot counts at which terminal lists obstruct the proposed rates

For optimal $`K`$-pivot Quicksort on a random permutation of distinct keys, the conjectured mean expansion with remainder $`O(1/n)`$ fails for some permissible elementary sorter for **every $`K\ge7`$**. For **every $`K\ge57`$**, some permissible sorter also violates the proposed rates $`O(n^{-1/2+\epsilon})`$ in Kolmogorov distance and in every finite Wasserstein order $`p\ge1`$, on the same subsequence as the mean failure, for a sufficiently small $`\epsilon>0`$ depending on $`K`$. The statements concern the freedom to choose the elementary sorting routine in §1.1. [HIKLN, equation (2) and the conjecture after it](https://arxiv.org/pdf/2503.22334v2#page=3)

The coupling argument below proves the conjectured distributional rates for every elementary sorter when the pivot count is at most 25. The proof also identifies the exact arities at which the terminal-leaf exponent crosses four values. It generalizes the [64-pivot example and its leaf-count argument](variants.md#why-large-arity-obstructs-a-universal-expansion). The thresholds describe this mechanism. They leave the positive cases of the mean conjecture at $`K=5,6`$, the unresolved distributional rates from 26 through 56, and sharp rates for a specified elementary sorter open.

## Locating the first nonprincipal roots

Set
```math
 P_K(s)=\prod_{j=0}^{K-1}(s+j)-(K+1)! .
```
It has the principal root 2. For each row below and every $`K\ge1`$, $`P_K`$ has a root other than 2 with real part greater than $`c`$ exactly when $`K\ge K_0`$. At $`K<K_0`$ all nonprincipal roots lie strictly to the left of $`c`$.

| $`c`$ | $`K_0`$ | rational height $`u`$ |
|---|---:|---:|
| $`0`$ | 7 | $`16/5`$ |
| $`1`$ | 13 | $`11/4`$ |
| $`3/2`$ | 26 | $`441/200`$ |
| $`7/4`$ | 57 | $`1741/1000`$ |

**Proof.** For $`0\le x<2`$, the equation $`\prod_{j=0}^{K-1}|x+j+iy|=(K+1)!`$ has a unique solution $`y_K(x)>0`$, continuous and strictly decreasing to zero as $`x\uparrow2`$. Indeed the product increases strictly with positive $`y`$, increases strictly with $`x`$, and at $`y=0`$ it is smaller than its value at $`x=2`$. The sum $`\Theta_K(x)=\sum_{j=0}^{K-1}\arg(x+j+i y_K(x))`$, with each argument in $`(0,\pi/2]`$, likewise decreases strictly to zero (for $`K=1`$ this follows directly). Nonreal roots on the upper half of this modulus curve occur at positive integer multiples of $`2\pi`$. There is no other root on the real half-line $`x\ge0`$ and, by the modulus bound, no nonprincipal root with real part at least 2.

At each tabulated point $`c+iu`$ and each $`K<K_0`$, the product of moduli exceeds $`(K+1)!`$ and the sum of arguments is less than $`2\pi`$. At $`K=K_0`$ the product of moduli is smaller and the sum of arguments is greater than $`2\pi`$. The [integer verifier](../code/check_leaf_thresholds.py) checks these finite inequalities by successive multiplication. Each factor contributes a positive angle at most $`\pi/2`$. Thus each change in sign of the running product's imaginary part crosses exactly one multiple of $`\pi`$; the program checks that no product lies on the real axis. It also checks $`(K_0+c)^2+u^2<(K_0+2)^2`$. The right side minus the left side increases with $`K`$ in place of $`K_0`$, since $`c<2`$. Hence every subsequent factor preserves the strict upper bound on the normalized modulus, and every added argument is positive. Evaluating on the true modulus curve gives $`\Theta_K(c)<2\pi`$ below the threshold and $`\Theta_K(c)>2\pi`$ at and above it. This proves the root assertions.

## Consequences for sorting costs

Let $`N_n`$ be the number of terminal lists of size $`K-1`$, with size $`K`$ handled by the pivot sorter. For $`K\ge7`$, let $`s`$ be the upper-half-plane root of largest real part other than 2. The argument above gives $`0<\Re s<2`$ and uniqueness at that real part up to conjugation. By the [leaf-count generating function](variants.md#a-leaf-count-with-a-large-oscillatory-term), every root is simple and
```math
 \sum_n \mathbb E N_n z^n
  =\sum_{P_K(r)=0}\frac{(K-1)!}{P'_K(r)}(1-z)^{-r}.
```
The principal root contributes $`c_K(n+1)`$ exactly. The binomial coefficient formula and the gamma ratio asymptotic at each remaining root yield
```math
 \mathbb E N_n=c_K(n+1)+2\Re(b_K n^{s-1})+o(n^\sigma),
 \qquad \sigma=\Re s-1,\qquad
 b_K=\frac{(K-1)!}{P'_K(s)\Gamma(s)}\ne0 .
```
Nonpositive integer roots contribute polynomials in $`z`$ and vanish at sufficiently large indices. This expansion applies also when $`-1<\sigma<0`$. At $`K\le6`$, by contrast, the individual nonprincipal terms of the same generating function are $`o(1/n)`$ or eventually zero.

Consider two elementary routines identical except at size $`K-1`$, with distinct comparison-count means on a uniformly permuted terminal list. The difference of their full means is the difference of those two means times $`\mathbb E N_n`$. If both full means had HIKLN's expansion, after the linear term their difference could involve only a multiple of $`\log n`$, a constant, and $`O(1/n)`$. The two opposite phases of $`b_K n^{i\Im s}`$ occur along integer subsequences, by rounding the exponentially spaced solutions of the phase equation. For $`\sigma>0`$ the oscillations exceed every logarithmic correction; for $`\sigma=0`$ they have two distinct subsequential limits. For $`-1<\sigma<0`$ the logarithmic and constant coefficients of the difference after subtracting $`c_K(n+1)`$ would have to be zero, leaving an error larger than $`1/n`$ along a suitable subsequence. This proves the mean obstruction from $`K=7`$. The same argument rules out a universal $`O(\log n)`$ remainder after the linear term from $`K=13`$.

For $`K\ge57`$, the exponent $`\sigma`$ exceeds $`3/4`$. Use four elementary routines with distinct means at the terminal size $`m=K-1`$. For example, selection sort the first $`j`$ keys and insert the rest by straight insertion, for $`j=3,4,5,6`$. Increasing $`j`$ to $`j+1`$ adds $`j`$ selection comparisons in place of the insertion step costing at most $`j/2+1<j`$ in expectation. All later insertion costs have the same expectations. Either end of this family also supplies two distinct routines when $`K\ge7`$.

The [conditional-variance and interpolation argument](variants.md#fluctuations-of-the-leaf-count) uses only $`1/2<\sigma<1`$, a unique pair of leading nonprincipal roots, and four such routines. Along a phase subsequence, conditioning the leaf count on its root split yields variance at least $`c n^{2\sigma}`$. The second divided differences of the four sorter cost variances in their terminal means equal $`\operatorname{Var} N_n`$, after subtracting the $`O(n)`$ terminal variance corrections. At most two sorters can then have variance errors $`o(n^{2\sigma})`$ at that scale, whereas at most one can have small mean error there. As made quantitative in the linked argument, some single sorter along a common infinite subsequence has mean error of order at least $`n^\sigma`$ and normalized second-moment discrepancy at least $`c' n^{2\sigma-2}`$. Truncating the square at radius $`4\log n`$ using HIKLN's Theorem 4 gives respective distance lower bounds $`c''n^{2\sigma-2}/\log^2 n`$ and $`c''n^{2\sigma-2}/\log n`$. Choose $`0<\epsilon<2\sigma-3/2`$. The resulting bounds contradict both rates. For $`K\le56`$ this terminal conditional-variance exponent lies below the rate needed for this contradiction.

## Positive distributional rates through 25 pivots

For **every fixed $`1\le K\le25`$**, every allowed fixed bounded elementary routine, every finite $`p\ge1`$, and every $`\epsilon>0`$, both conjectured distributional distances are $`O(n^{-1/2+\epsilon})`$. In particular, for $`7\le K\le25`$ the distributional conclusion holds even for routines violating the proposed refined mean expansion.

**The mean.** Write $`M_n=\mathbb E X_n`$, $`D`$ for the uniform $`(K+1)`$-gap vector, $`\gamma=\mathbb E[\min_T L_T(D)]`$ and $`\alpha=\gamma/\mathbb EH(D)`$. Given $`D`$, the child counts $`I_i`$ are multinomial with total $`N=n-K`$ and probabilities $`D_i`$. HIKLN's mean partition cost is $`\gamma n+O_K(1+\log^2 n)`$ by their Lemma 8, including the bounded cost of sorting the pivots. Write $`\widehat D=I/N`$ for $`N>0`$. Conditional on $`D`$,
```math
 0\le H(D)-\mathbb E[H(\widehat D)\mid D]
 =\mathbb E\!\left[\sum_i\widehat D_i\log(\widehat D_i/D_i)\mid D\right]
 \le\sum_i\frac{\operatorname{Var}(\widehat D_i\mid D)}{D_i}=K/N .
```
The upper bound uses $`\log z\le z-1`$, with the continuous convention when $`\widehat D_i=0`$. Therefore $`n\log n-\mathbb E\sum I_i\log I_i=n\mathbb E H(D)+O_K(1+\log n)`$. The sequence $`A_n=M_n-\alpha n\log n`$ satisfies the ordinary $`(K+1)`$-ary mean recurrence with deterministic toll $`O_K(1+\log^2 n)`$ and bounded initial data. The mean transfer theorem for arity at most 26 now gives
```math
 M_n=\alpha n\log n+\beta n+o(\sqrt n).
```
The theorem permits signed tolls and initial values incorporated into the toll. [Fill and Kapur, Theorem 4.5(a)](https://arxiv.org/pdf/math/0306050) · [HIKLN, Lemma 8 and recurrences (7)–(10)](https://arxiv.org/pdf/2503.22334v2#page=6)

**The one-partition error.** Let $`P_n`$ be the comparison toll at the root and put $`L^*(D)=\min_T L_T(D)`$. For each finite $`p\ge1`$,
```math
 \|P_n-nL^*(D)\|_p=O_{K,p}(\sqrt n).
```
Given $`D`$, the successive nonpivot labels are independent with law $`D`$. Before record $`j+1`$ the tree minimizes observed gap counts plus the unit pseudocounts of the optimal strategy. Its conditional expected cost exceeds $`L^*(D)`$ by at most $`2K\|\widehat D_j-D\|_1+O_K(1/j)`$, by comparing the empirical minimizer with the minimizer at $`D`$. Here $`\widehat D_j`$ uses the first $`j`$ labels. Each coordinate has conditional $`L^p`$ error $`O_p(j^{-1/2})`$ uniformly in $`D`$, by integrating Hoeffding's bound. Summing these conditional mean errors in $`L^p`$ costs $`O_{K,p}(\sqrt n)`$. Subtracting the conditional mean of each actual comparison count gives bounded martingale differences, whose sum has the same $`L^p`$ bound by the bounded-differences martingale inequality. The first observation, pivot sorting and the replacement of $`N`$ by $`n`$ cost $`O_K(1)`$.

Let $`Y_n=(X_n-M_n)/n`$ and $`Z=Z_K`$ be its centered limit. The centered root toll at size $`n`$ is $`b_n=(P_n-M_n+\sum_i M_{I_i})/n`$; the limiting root toll is $`b=L^*(D)-\alpha H(D)`$. Uniformly in possible sizes $`0\le I_i\le n`$, the total of the $`o(\sqrt n)`$ mean remainders is $`O_K(\sqrt n)`$. Also $`\|(I_i/n)-D_i\|_p=O_{K,p}(n^{-1/2})`$, by the same binomial estimate. On $`[0,1]`$, $`z\log z`$ at arguments a distance $`\delta`$ apart differs by at most $`\delta(2+|\log\delta|)`$, by integration. Splitting at $`\delta=1/n`$ thus gives
```math
 \|b_n-b\|_p=O_{K,p}((1+\log n)/\sqrt n).
```
In this substitution $`\sum_i I_i=n-K`$, introducing only $`O_K((1+\log n)/n)`$ from the leading logarithm and the linear coefficient.

**The coupling.** Define $`\Delta_p(n)=W_p(Y_n,Z)`$, using $`Y_0=0`$. Fix $`r=1/2-\eta`$ with $`0<\eta<1/2`$. For each even $`p\ge2`$ we prove $`\Delta_p(n)\le C_p n^{-r}`$ for $`n\ge1`$. Conditional on the root data, couple $`Y_{I_i}`$ and $`Z_i`$ optimally by the common-quantile coupling, using fresh independent uniforms per child. In one dimension this coupling is optimal in all finite Wasserstein orders simultaneously. Set $`U_i=(I_i/n)(Y_{I_i}-Z_i)`$. Given the root data, these variables are independent and centered. The total cost difference in the coupled recurrences equals
```math
 \sum_i U_i+(b_n-b)+\sum_i(I_i/n-D_i)Z_i .
```
The last two terms together have $`L^p`$ norm $`o(n^{-r})`$, using independence of each $`Z_i`$ from root data and HIKLN's finite moments. For large $`n`$ there is $`\theta_p<1`$ such that $`\mathbb E\sum_i(I_i/n)^{p(1-r)}\le\theta_p`$, since $`I/n\to D`$ in probability and $`\sum_iD_i^{p(1-r)}<1`$ almost surely.

Induct on even $`p`$, and for each $`p`$ on $`n`$. In the expansion of $`\mathbb E(\sum_i U_i)^p`$, terms involving first powers vanish by conditional centering. The pure $`p`$-th powers sum to at most $`\theta_p C_p^p n^{-pr}`$ by the size induction. Every remaining term uses exponents between 2 and $`p-2`$. By the induction on moment order, conditional independence, and the common-quantile coupling, their absolute sum is at most $`B_p n^{-pr}`$ for a constant independent of $`C_p`$. Indeed, for such an exponent $`j`$, the conditional $`L^j`$ norm of $`U_i`$ at size $`I_i=h\ge1`$ is at most $`C_{p-2} n^{-r}(h/n)^{1-r}`$; when $`h=0`$, $`U_i=0`$. At $`p=2`$ the mixed sum is zero. Minkowski's inequality now bounds $`n^r\Delta_p(n)`$ by $`(\theta_p C_p^p+B_p)^{1/p}+o(1)`$. Choose $`C_p`$ large enough for a strict margin and the finitely many initial sizes. This completes the induction and bounds every finite Wasserstein order by monotonicity.

Finally HIKLN's Theorem 6 gives $`Z`$ a bounded density. For a coupling at distance $`\Delta_p(n)`$, bracketing the distribution functions at displacements $`\pm h`$ gives
```math
 d_{\rm KS}(Y_n,Z)\le h\|f_Z\|_\infty+\Delta_p(n)^p h^{-p}.
```
Optimizing $`h`$ gives $`O(n^{-r p/(p+1)})`$. For any prescribed $`\epsilon>0`$, choose $`\eta`$ small and then $`p`$ large. This proves the claim and leaves $`26\le K\le56`$ between the positive rate theorem and the universal counterexamples.


## Bounds between the two arity thresholds

For every $`K\ge26`$, let $`\sigma=\Re s-1`$ as above, so $`1/2<\sigma<1`$. For all permitted fixed elementary sorters the same two distances satisfy $`O_{K,p,\epsilon}(n^{\sigma-1+\epsilon})`$ for every $`\epsilon>0`$ (with no $`p`$ needed in the Kolmogorov bound). In particular, this gives a polynomial convergence rate throughout $`26\le K\le56`$.

In the recurrence for $`A_n`$, call its $`O_K(1+\log^2 n)`$ toll $`b_n^0`$. Fix $`\sigma<B<1`$. Apply Fill and Kapur's Theorem 4.5(b) twice, to the auxiliary tolls $`n^B+b_n^0`$ and $`n^B`$. Both are asymptotic to $`n^B`$, with $`B>1/2`$ and $`\Re s<1+B`$. The terms of order $`n^B`$ in the two conclusions agree, since their coefficient depends only on $`K,B`$ and the leading toll coefficient. Subtracting by linearity gives $`A_n=\beta n+o(n^B)`$. Bounded initial data can be included in the finitely many small tolls as before. Thus the preceding root coupling gives $`\|b_n-b\|_p=O(n^{B-1}+(1+\log n)n^{-1/2})`$. The even-moment induction works for every $`0<r<1-B`$; in particular its strict-contraction exponent $`p(1-r)`$ still exceeds one. Taking $`B`$ down toward $`\sigma`$, and then $`p`$ large for the Kolmogorov estimate, proves the stated exponent. Whether the optimal marginal coupling eliminates the leading oscillatory contribution on $`26\le K\le56`$ remains open.
