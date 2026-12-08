# Symbol comparisons in Quicksort

**Research status.** Two arguments below are proposed here for review. They give a sufficient condition for the almost-sure convergence asked about by Fill and a computable value for the variance left unspecified by Bindjeme and Fill. Neither independent peer review nor priority is claimed. The numerical enclosure is conditional on the derivation of the series. See the [joint audit of this note and the endpoint example](../audit/symbols.md).

## Model and literature

Use a single stream of independent identically distributed infinite words on a finite ordered alphabet. Choose the earliest key in each recursive subproblem as pivot. Each key comparison scans through the first differing symbol, starting again at the first symbol. Let $`S_n`$ count these symbol comparisons. Write $`p_w`$ for the probability of prefix $`w`$, $`q_k=\sum_{|w|=k}p_w^2`$ and $`S(t)=S_{N(t)}`$ for a rate-one Poisson clock independent of the keys. All conditions below imply no ties almost surely.

- [Fill and Janson (2012), Theorem 1.1](https://doi.org/10.1214/EJP.v17-1812) found the fair-bit mean, with leading term $`n(\ln n)^2/\ln 2`$ and a periodic fluctuation on the scale of $`n`$. [Vallée, Clément, Fill and Flajolet (2009), Theorem 1](https://www.ams.jhu.edu/~fill/papers/symbols.pdf) extend the mean analysis to other sources under analytic hypotheses.
- [Fill (2013), Theorems 3.1 and 4.1, Remark 3.2(f)](https://arxiv.org/pdf/1202.2601) proves $`L^p`$ convergence of $`(S(t)-\mathbb E S(t))/t`$ to $`Y`$ under $`\sum_k q_k^{1/p} < \infty`$ for $`p\ge2`$. His fixed-size theorem uses an exponent $`1/p'`$ for some $`p'>p`$. The remark asks for conditions giving almost-sure convergence in both settings.
- [Bindjeme and Fill (2012), §1, Theorem 2.1 and Proposition 2.4](https://arxiv.org/pdf/1201.6444) prove nondegeneracy of $`Y`$ and nonnegative covariance of Poissonized comparison costs for individual prefixes. They explicitly leave the value of $`\mathrm{Var}Y`$ undetermined. Thus the order of variance for fair bits is already settled.
- The [Johns Hopkins dissertation index](https://engineering.jhu.edu/ams/academics/graduate-studies/doctoral-program/dissertations/) also lists Bindjeme's 2012 thesis *A Repertoire of Cost Functions for the Quicksort Algorithm*. Its full text was not verified in this search. [Fill and Matterer (2025)](https://doi.org/10.1017/S0963548325100102) study QuickVal, a selection algorithm with a different cost process.

## 1. Almost-sure convergence under a power summability condition

**Proposition.** Suppose for some $`0 < \alpha < 1/2`$,

```math
A=\sum_{k\ge0}q_k^\alpha < \infty.
```

Then almost surely both $`(S(t)-\mathbb E S(t))/t`$ and $`(S_n-\mathbb E S_n)/n`$ converge to Fill's $`Y`$. This covers the source hypotheses of his fixed-size theorem by taking $`\alpha=1/p'`$, including every nondegenerate memoryless source. At the weaker endpoint $`\sum_k\sqrt{q_k} < \infty`$ alone, see the [proposed counterexample](endpoint.md).

### Proof

Fix a level $`k`$. Keys with any given prefix $`w`$ form a contiguous interval of ranks. Comparisons internal to this interval are exactly the ones made when sorting its subsequence alone. Thus $`S(t)=\sum_k S_k(t)`$, where $`S_k(t)`$ is the sum of key-comparison costs over prefixes at level $`k`$. At this level the streams are independent Poisson processes of rates $`p_w`$, with independent uniform relative-rank insertions within each stream. We omit zero rates. We use the filtration revealing only these streams' arrival times and insertion ranks at the chosen level. The filtration does **not** reveal the exact keys. Conditional on their values the next insertion need not choose a uniform gap. The sequence of insertion ranks is independent because, for each finite sample, the successive ranks encode its uniformly random permutation bijectively. We never require a common martingale filtration across levels.

For one stream let $`K_m`$ be the number of key comparisons on the first $`m`$ keys, $`\kappa_m=2(m+1)H_m-4m`$ its mean and $`T_m=(K_m-\kappa_m)/(m+1)`$. Here $`H_m`$ is the harmonic number and $`H_0=0`$. The next insertion adds its search-tree depth $`D_m`$. The sum of depths of the $`m+1`$ external gaps is $`K_m+2m`$, by induction on insertions. Consequently its conditional mean given past ranks is

```math
B_m=\frac{K_m+2m}{m+1}=T_m+b_m,\qquad b_m=2H_{m+1}-2.
```

We use $`\mathbb E D_m^2\le C\log^2(m+1)`$ for $`m\ge1`$, with $`D_0=0`$. Indeed, conditional on the new rank, its ancestors on either side are successive record minima of the earlier arrival times, read from the new rank outwards. On each side the record indicators are independent with probabilities $`1/i`$, by uniform relative ranks. Squaring the sum of the two counts gives the bound.

Let $`P`$ be Poisson with mean $`v`$, independent of the rank sequence, and $`T=\lim_m T_m`$. Put $`\eta=1/2-\alpha`$. The following single-stream estimates hold for $`v>0`$ with constants depending only on $`\alpha`$.

```math
\mathbb E D_P^2\le C v^{2\alpha},\qquad
\| B_P-\mathbb E B_P-T\|_2\le C v^{-\eta}.
```

For the first use $`\log^2(m+1)\le C_\alpha m^{2\alpha}`$ and Jensen's inequality. For the second, [Bindjeme and Fill (2012), Theorems 1.1, 1.2 and 1.4](https://arxiv.org/pdf/1201.6445#page=2) use this same coupling and denominator $`m+1`$ and give $`\mathbb E(T_m-T)^2=O(\log(m+2)/(m+1))`$. For $`v\ge2`$ split at $`P=v/2`$ and use the exponential lower-tail bound on $`P`$. This gives $`O(\log(v+2)/v)`$ for the squared residual. Also $`\mathrm{Var}(b_P)=O(1/v)`$ by comparing with $`b_{\lfloor v\rfloor}`$, using $`|b_{m+1}-b_m|=2/(m+2)`$ above the split and the same lower-tail bound below it. For $`v\le2`$ the norms are bounded.

With subscripts $`w`$ indicating the corresponding independent streams and $`P_w(u)`$ their counts, set

```math
F_k(u)=\sum_{|w|=k}p_w B_{w,P_w(u)},\qquad Z_k=\sum_{|w|=k}p_w T_w.
```

For the compensator one can use left limits, which do not change the time integral. Then $`M_k(t)=S_k(t)-\int_0^t F_k(u)\,du`$ is a square-integrable martingale. Indeed the jump rate in stream $`w`$ is $`p_w`$ and its conditional mean increment is $`B_{w,P_w(u-)}`$. The compensated process has second moment equal to the expected sum of squared jumps. On bounded intervals all these operations are integrable since the total arrival count has Poisson law and every depth is at most that count. Conditioning on the pre-arrival state and averaging over the independent insertion rank gives

```math
\begin{aligned}
\mathbb E M_k(t)^2
&=\sum_{|w|=k}p_w\int_0^t\mathbb E D_{w,P_w(u)}^2\,du\\[3pt]
&\le C t^{1+2\alpha}\sum_{|w|=k}p_w^{1+2\alpha}
\le C t^{1+2\alpha} q_k^{2\alpha}.
\end{aligned}
```

The last step uses concavity of $`x^{2\alpha}`$ with weights $`p_w`$. The single-stream residuals have mean zero. When we square the norm of their weighted sum, independence within the level and $`2-2\eta=1+2\alpha`$ give

```math
\|F_k(u)-\mathbb E F_k(u)-Z_k\|_2\le C u^{-\eta}q_k^\alpha.
```

In fact $`S_k(t)-\mathbb E S_k(t)-tZ_k`$ equals $`M_k(t)`$ plus the integral of this residual. Doob's maximal inequality bounds the first term up to $`2r`$. For the second take the integral of absolute values up to $`2r`$ and use Minkowski's inequality. Division by $`r`$ gives for $`r\ge1`$

```math
\left\|\sup_{r\le t\le2r}
\left|\frac{S_k(t)-\mathbb E S_k(t)}t-Z_k\right|\right\|_2
\le C r^{-\eta}q_k^\alpha.
```

Now $`\sum_k\|Z_k\|_2=\sqrt{\mathrm{Var}T}\sum_k\sqrt{q_k} < \infty`$. Expected costs on every bounded time interval are finite by the all-pairs bound $`\mathbb E S(t)\le (t^2/2)\sum_k q_k`$. On each such interval the nonnegative level costs are bounded by their values at the right endpoint, whose sum has finite mean. This gives simultaneous convergence over time and justifies taking the supremum after summing. Summing the maximal bound over $`k`$ and $`r=2^j`$, $`j\ge0`$, gives a finite sum even in $`L^1`$. Thus the dyadic suprema for the total centered cost minus $`\sum_k Z_k`$ tend to zero almost surely. Fill's $`L^2`$ result identifies $`Y=\sum_k Z_k`$.

To remove the clock, write $`f(n)=\mathbb E S_n`$. For the next key the prefix count conditional on its prefix $`w`$ is binomial with mean $`np_w`$. Using $`b_m\le C m^\alpha`$ and concavity twice gives

```math
0\le f(n+1)-f(n)\le C n^\alpha\sum_{k,w:\,|w|=k}p_w^{1+\alpha}\le C A n^\alpha.
```

It follows that $`|\mathbb E S(t)-f(\lfloor t\rfloor)|=O(t^{1/2+\alpha})`$ for $`t\ge1`$ by Cauchy–Schwarz applied to $`(|N(t)-t|+1)(N(t)+t)^\alpha`$. The time $`\tau_n`$ of arrival number $`n`$ satisfies $`\tau_n=n+O(\sqrt{n\log\log n})`$ almost surely by the law of the iterated logarithm. The increment bound now gives $`\left.(\mathbb E S(t))\right|_{t=\tau_n}-f(n)=o(n)`$ almost surely, evaluating the deterministic mean function at a random time. Since $`S(\tau_n)=S_n`$ and $`\tau_n/n\to1`$, this proves the fixed-size claim. Both the fixed-size sequence and $`\sum_k Z_k`$ depend only on the keys, so the conclusion also holds on the original space without the auxiliary clock. $`\square`$

## 2. A covariance formula and the fair-bit variance

Represent words by uniform quantiles so that a prefix $`w`$ is an interval $`I_w`$ of length $`p_w`$. For any interval $`I`$ write $`X(I)=|I|T_I`$, where $`T_I`$ is the ordinary key-comparison limit on the subsequence falling in $`I`$. The variables use the same underlying arrivals. Set

```math
g(x)=1+2x\log x+2(1-x)\log(1-x),\qquad
\sigma^2=\mathrm{Var}T=7-2\pi^2/3.
```

Take $`0\log 0=0`$. The first-pivot recurrence holds jointly in this construction. If $`U`$ is the first point of $`I=[a,b]`$ then

```math
X(I)=|I|g((U-a)/|I|)+X([a,U))+X((U,b]).
```

Indeed, take the ordinary finite recurrence on the subsequence, insert $`\kappa_m`$ above, divide by its size, and let the size tend to infinity. The two relative child sizes converge to their lengths divided by $`|I|`$ and the centered deterministic toll converges to $`g`$. Conditional on the pivot, future streams on disjoint children are independent. The specific endpoint notation merely excludes the pivot from both children.

**Proposition.** For $`J\subseteq I`$ of positive length, put $`s,t`$ equal to the left and right overhangs of $`I`$ beyond $`J`$, in units of $`|J|`$. Then

```math
\mathrm{Cov}(X(I),X(J))=|J|^2[c(s)+c(t)].
```

Define $`c`$ by continuity at zero with $`c(0)=c_0=\sigma^2/2`$ and by integrating the following derivative for $`s>0`$,

```math
h(s)=2\int_0^1 g(x)(s+x)\log(s+x)\,dx,
\qquad
c'(s)=\frac{h'(s)}{1+s}+s\int_s^\infty\frac{h'(v)}{v^2(1+v)^2}\,dv.
```

This gives the variance under Fill's condition $`\sum_k\sqrt{q_k} < \infty`$. Sum $`\sigma^2 p_w^2`$ over all prefixes including the empty one, then add twice the displayed covariance over all proper ancestor–descendant prefix pairs. Disjoint prefixes have independent subsequences. Different prefixes with the same interval still count separately. In fact $`\|Z_k\|_2=\sigma\sqrt{q_k}`$ even at this endpoint. The level sums converge absolutely in $`L^2`$ by Fill's decomposition, and the covariance terms are nonnegative as shown below.

### Proof of the covariance formula

Rescale to $`J=[0,1]`$ and $`I=[-s,1+t]`$ and let $`C(s,t)`$ denote the covariance in these coordinates. Condition on the first point of $`I`$. For a point outside $`J`$ only one child contributes. For a point $`x`$ inside $`J`$ both intervals split, with two matching child pairs. Every child variable has conditional mean zero, including the unchanged inner variable if the pivot is outside $`J`$. With $`L=1+s+t`$, the integrated product of root tolls is

```math
L\int_0^1g((s+x)/L)g(x)\,dx=h(s)+h(t).
```

Indeed the constant and the $`\log L`$ terms integrate to zero and reflection handles the right overhang. The matching left pair has inner length $`x`$ and the right pair has length $`1-x`$. Reflect the integration variable for the latter. Multiplying the conditional expectation by $`L`$ gives

```math
\begin{aligned}
(1+s+t)C(s,t)={}&h(s)+h(t)+\int_0^s C(u,t)\,du+\int_0^t C(s,v)\,dv\\[3pt]
&+\int_0^1 x^2[C(s/x,0)+C(0,t/x)]\,dx.
\end{aligned}
```

Uniqueness holds among functions with $`|C(s,t)|\le B(1+s+t)`$ for some $`B`$. For the difference of two solutions, iterate the homogeneous recursion through $`d`$ levels of the outer interval's split tree. Each remaining term is bounded by a constant times the outer cell length times its overlap length with $`J`$, hence by the squared cell length times that constant. The expected sum of squared lengths is $`(1+s+t)^2(2/3)^d`$. The actual covariance satisfies the growth bound by Cauchy–Schwarz.

Substitute $`C(s,t)=c(s)+c(t)`$. The terms $`s c(t)+t c(s)`$ cancel and the remaining difference of the two sides is a sum of identical one-variable expressions at $`s`$ and $`t`$. Taking $`s=t`$ shows that each must vanish. This gives

```math
(1+s)c(s)=h(s)+\int_0^s c(u)\,du+\int_0^1 x^2c(s/x)\,dx+c_0/3.
```

At zero this holds since $`2h(0)=\int_0^1 g(x)^2dx=\sigma^2/3`$, the last equality following from the variance recurrence. To check the derivative, put $`y=c'`$ and $`F(s)=s(1+s)\int_s^\infty h'(v)/[v^2(1+v)^2]\,dv`$. The defining formula for $`y`$ yields $`(1+s)y=h'+F`$ and direct differentiation gives $`(F/s^2)'=-y/s^3`$. Thus $`F=s^2\int_s^\infty y(v)/v^3\,dv=\int_0^1x y(s/x)\,dx`$, exactly the derivative required. Here $`h'(s)=2\int_0^1 g(x)\log(s+x)\,dx`$ is bounded near zero by integrability of $`|\log x|`$. At infinity the first two terms of the logarithmic expansion vanish by $`\int_0^1 g(x)\,dx=\int_0^1 xg(x)\,dx=0`$, so $`h'(s)=O(s^{-2})`$. In particular $`F/s^2`$ vanishes at infinity, $`y`$ is bounded near zero and integrable at infinity, and $`c`$ is bounded and continuous. These bounds justify differentiating and recovering the equation from its value at zero. Uniqueness proves the claim. $`\square`$

### Explicit positive series

Expand $`(s+x)\log(s+x)`$ in powers of $`(1-x)/(1+s)`$. The constant and linear terms integrate to zero against $`g`$. Direct integration gives $`\int_0^1 x^m g(x)\,dx=(1-2H_{m+1}/(m+2))/(m+1)`$. Therefore

```math
h(s)=\sum_{k\ge0}\frac{a_k}{(1+s)^{k+1}},\qquad
a_k=\frac{2(1-2H_{k+3}/(k+4))}{(k+1)(k+2)(k+3)}>0.
```

The inequality follows by induction from $`2H_3 < 4`$. The series and its first derivative converge absolutely even at zero. Thus $`c`$ decreases, and integrating its derivative by exchanging the two integrals gives

```math
c_\infty=\lim_{s\to\infty}c(s)
=\frac{c_0}{2}+\sum_{k\ge0}a_k\left(\frac1{k+2}+\frac1{k+3}\right)>0,
```

using $`\sum_k a_k=h(0)=c_0/3`$. In fact

```math
c_\infty=\frac{\pi^2}{6}-\frac32.
```

To verify this simplification set $`m=k+3`$ and $`U_m=-1/(m-2)+1/m+2/(m-1)^2`$. Directly clearing denominators gives

```math
\begin{aligned}
a_{m-3}\left(\frac1{m-1}+\frac1m\right)
={}&H_{m-1}U_m-H_mU_{m+1}\\[3pt]
&+\frac1{m-2}-\frac4{m-1}+\frac3m+\frac2{m^2}.
\end{aligned}
```

Summing from $`m=3`$ gives $`H_2U_3=-1/4`$ from the telescoping terms, $`-1/2`$ from the three simple fractions and $`\pi^2/3-5/2`$ from the double pole. Adding $`c_0/2`$ gives the claim.

For $`z=1/(1+s)`$ and $`\Delta(s)=c(s)-c_\infty`$, the same exchange yields

```math
\Delta(s)=\int_s^\infty (-h'(v))\left[\frac1{1+v}+\frac{1-s^2/v^2}{2(1+v)^2}\right]dv.
```

Inserting the series and changing variables to $`u=1/(1+v)`$ gives

```math
\Delta(s)=\sum_{k\ge0}(k+1)a_k
\left[\frac{z^{k+2}}{k+2}
+\sum_{n\ge k+3}\frac{(k+4)z^n}{n(n+1)(n+2)}\right].
```

For the second term expand $`(1-u)^{-2}`$ in $`\tfrac12\int_0^z u^{k+2}(1-s^2u^2/(1-u)^2)\,du`$ and use $`s=(1-z)/z`$. Specifically, before collecting powers this integral equals

```math
\frac{z^{k+3}}{2(k+3)}
-\frac{(1-z)^2}2\sum_{r\ge0}\frac{(r+1)z^{k+3+r}}{k+5+r}.
```

The coefficient at $`n=k+3`$ is $`1/[(k+3)(k+5)]`$. For higher powers, taking the second difference gives $`(k+4)/[n(n+1)(n+2)]`$. Continuity and monotone convergence extend the resulting positive series to $`z=1`$.

### Fair bits

At depth $`i`$ the sum of squared prefix masses is $`2^{-i}`$. The $`2^d`$ descendants of any one prefix at distance $`d\ge1`$ have overhangs $`(j,2^d-1-j)`$ for $`0\le j < 2^d`$. Summing the diagonal, then the two orientations of each nested pair, gives

```math
\begin{aligned}
V=\lim_{n\to\infty}\frac{\mathrm{Var} S_n}{n^2}
&=2\sigma^2+8\sum_{d\ge1}4^{-d}\sum_{j=0}^{2^d-1}c(j)\\[3pt]
&=4c_0+8\left[\frac{c_0+2c_\infty}{3}+\sum_{j\ge1}w_j\Delta(j)\right],\qquad
w_j=\frac43\,4^{-\lceil\log_2(j+1)\rceil}.
\end{aligned}
```

Here the off-diagonal factor eight comes from counting the pair twice, adding both overhangs and summing $`\sum_{i\ge0}2^{-i}=2`$. The total weight of $`j=0`$ is $`\sum_{d\ge1}4^{-d}=1/3`$ and the other weights sum to $`2/3`$. The fixed-size identification uses Fill's Theorem 4.1 with $`p=2`$. The same constant applies to $`\mathrm{Var}S(t)/t^2`$ by his Theorem 3.1.

Run [the standard-library Python script](../code/symbol_variance.py) from the repository root with `python3 code/symbol_variance.py`. With its default parameters it gives

```math
2.191382478966\ \le V\le\ 2.191382485028.
```

The [independent integral check](../code/symbol_integral_check.py) tests the unsplit root toll and recomputes the variance numerically without the positive series. It supplies no interval guarantees. The enclosure above comes from the rational script, which retains the series even for the now simplified constant. It bounds $`\pi`$ using consecutive alternating partial sums in Machin's formula and works with exact fractions. The following bounds explain all omitted terms.

1. Truncating $`c_\infty`$ before $`k=K`$ omits at most $`\sum_{k\ge K}4/(k+1)^4\le4/(3K^3)`$.
2. At every integer $`j\ge1`$, $`z\le1/2`$. Dropping powers above $`N`$ in $`\Delta(j)`$ costs at most $`2^{-N-1}c_0`$ since the coefficients are positive and sum to $`\Delta(0) < c_0`$. The weights sum to at most one.
3. As $`\Delta(j)\le c_0/(j+1)^2`$ and $`w_j\le4/[3(j+1)^2]`$, the weighted tail for $`j>J`$ is at most $`4c_0/[9(J+1)^3]`$. Downward rounding of the first $`J`$ contributions adds at most $`J\cdot10^{-20}`$ to the error before multiplication by eight.

## Further questions

- The [iterated-logarithm test](symbol-progress.md) narrows the gap to the [endpoint counterexample](endpoint.md). Is there a characterization for individual sources?
- For independent fair bits, is there a useful closed form for $`V`$? The explicit series gives certified arithmetic bounds conditional on the derivation, without a closed-form simplification.
- How do the residual scale and limiting law change for biased or dependent symbols? The [fair-bit calculation](symbol-progress.md#2-the-fixed-size-fair-bit-residual) treats independent fair bits and isolates the [effect of a Poisson clock](symbol-progress.md#3-a-poisson-clock-changes-the-leading-scale).
