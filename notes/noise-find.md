# Selection under bounded densities

**Proposed proofs, 8 December 2026.** For the stable first-pivot algorithm and the stable first-middle-last median-of-three algorithm, the general upper bound for Hoare's Find survives arbitrary i.i.d. noise with a density cap. This part of the [Fouz–Kufleitner–Manthey–Zeini Jahromi conjecture, §7](https://arxiv.org/pdf/0904.3898#page=21) behaves differently from [sorting and selection of the median](smoothed.md). The latter is a question about a smaller, rank-specific upper bound.

**Median selection.** Sections 3–7 propose the following sharp worst-case bounds over shifts and log-concave noise densities capped by $`\phi`$. Put $`d=1/\phi`$. Each bound applies to every stable pivot rule that takes a value between the two endpoints, inclusive. Uniform noise of width $`d`$ attains the corresponding order for suitable shifts.

| Width | Order of the worst expected partition cost | Proof |
|---|---|---|
| $`d>2`$ | $`n\log(1+\min\{n,d/(d-2)\})`$ | [§6](#6-sharp-dependence-as-the-width-approaches-two) |
| $`d=2`$ | $`n\log n`$ | [§5](#5-the-critical-cap-for-log-concave-noise) and [§6](#6-sharp-dependence-as-the-width-approaches-two) |
| $`0 < d < 2`$ | $`n[\log n+(1-d/2)\min\{n,\sqrt{n/d}\}]`$ | [§7](#7-the-other-side-of-the-transition) |

For each fixed $`d>2`$ this is linear. [Section 4](#4-what-unimodality-alone-buys) shows why unimodality alone does not give the same uniformity over densities.

## 1. General result

Fix $`n\ge2`$ and arbitrary $`s_i\in[0,1]`$. Let $`X_i=s_i+\xi_i`$ for independent noises of a common density $`f\le\phi`$ on the line. Write $`F_P(X,k)`$ for the number of partition comparisons to select rank $`k`$ under pivot rule $`P`$. Each strict sublist retains the original order. Write $`q=\min(1,\phi)`$. Then

```math
\mathbb E\max_{1\le k\le n}F_P(X,k)
=O\left(n+nq\sqrt{n\phi}\right).
\tag{1}
```

The constant is absolute. The maximum is **inside** the expectation. The result holds for every rule choosing a pivot value between the current first and last values, by the [deterministic comparison with two first-pivot runs](noise-progress.md#4-endpoint-domination-for-sorting-and-selection) and reversal of the shifts. The probabilistic proof below only has to treat the first pivot. It does not assume that the positions chosen along a search path remain independent after that path is revealed.

**Sharpness for a fixed target.** Take both suprema below over shifts $`s\in[0,1]^n`$ and common noise densities $`f\le\phi`$. For every stable rule $`P`$ taking a pivot between the current endpoint values, inclusive, the proposed sharp order is

```math
\sup_{s,f}\mathbb E F_P(X,n)
\asymp
\sup_{s,f}\mathbb E\max_{1\le k\le n}F_P(X,k)
\asymp
n+nq\min\{n,\sqrt{n\phi}\}.
```

The constants are absolute. For the upper bound combine (1) with the quadratic ceiling, observing that the ceiling is needed only when $`\phi>n`$, so $`q=1`$. The [lower bound in §9](#9-a-fixed-target-already-attains-the-worst-order) uses uniform noise and asks for the maximum key. No choice of rank after perturbation is needed for that bound. Compare the published uniform-noise results for the [first pivot, Theorem 2.1](https://arxiv.org/pdf/0904.3898#page=7) and [median of three, Theorem 5.1](https://arxiv.org/pdf/0904.3898#page=18).

## 2. Block estimate for the first pivot

Charge the first pivot separately at cost at most $`n`$. For each power of two $`t < n`$ consider the **original positions** $`t+1,\ldots,\min(2t,n)`$. After the prefix of $`t`$ keys, take the $`t+1`$ intervals between consecutive sorted prefix values, including the two unbounded intervals. Call these gaps.

A search path uses pivots in strictly increasing order of input position. If its first pivot after the prefix exists, the current list has no prefix key and is a contiguous interval of ranks containing the target. It is therefore contained in one gap. Every later subproblem on the path stays in this gap. In the block the pivots below the target have strictly increasing values and those above it have strictly decreasing values. There may also be one pivot equal to the target. These deterministic statements hold for every target simultaneously.

Put $`L=\log(t+1)`$. We prove that with failure probability $`O((t+1)^{-4})`$, simultaneously for all gaps,

* the gap contains $`O(n(q+L/t))`$ keys after the prefix,
* every target's path in the gap uses $`O(\sqrt{t\phi}+L)`$ pivots in the block.

**Empty raw intervals.** For a gap $`(a,b)`$ the interval $`D=(a,b-1)`$ contains no raw prefix value $`\xi_i`$. A raw value there would shift into the gap. Use the empty set when $`b-1\le a`$ and the natural convention at infinite endpoints. With the stated probability bound every such interval has raw probability mass $`O(L/t)`$. Indeed the probability integral transform sends the raw prefix to $`t`$ independent uniforms, and every empty interval has mass at most the largest uniform spacing, almost surely. For $`0\le u\le1`$ the probability that this spacing exceeds $`u`$ is at most $`(t+1)(1-u)^t`$, by the uniform simplex law of the spacings. Take $`u=8L/t`$ when this is below one. Flat parts of the raw CDF do not affect the bound.

**Number of remaining keys.** Besides raw values in $`D`$, every later key in the gap must have shifted value in one of

```math
(a,a+1],\qquad [b-1,b).
```

Omit a strip at an infinite endpoint. This follows by considering raw values at most $`a`$ and at least $`b-1`$. Each strip has probability at most $`q`$ for each key, conditionally on the prefix. Thus the mean number in the gap after the prefix is at most $`n(2q+O(L/t))`$. The mean number with raw value in $`D`$ in the next block alone is $`O(L)`$. Both are sums of conditionally independent indicators. For a sum $`S`$ with mean $`\mu`$, $`\mathbb E e^S\le e^{(e-1)\mu}`$ gives $`\Pr(S>2\mu+8L)\le e^{-8L}`$. A union bound over gaps proves the first assertion and bounds the block's raw exceptions per gap by $`O(L)`$.

**Monotone subsequences.** Condition only on the prefix, so each strip is fixed. For a prescribed set of $`j`$ block positions the probability of increasingly ordered shifted values in the strip is at most $`\phi^j/j!`$, by integrating the product density over the ordered simplex of a unit interval. Thus the probability that such an increasing subsequence exists is at most

```math
\binom tj\frac{\phi^j}{j!}
\le \left(\frac{e^2 t\phi}{j^2}\right)^j.
```

The same holds for decreasing subsequences. For $`j=\lceil 10(\sqrt{t\phi}+L)\rceil`$ the event is impossible if $`j>t`$ and otherwise the bound is at most $`e^{-2j}`$. Union over all strips, orientations and gaps proves the second assertion by the two monotone sequences on any path, allowing all the raw exceptions and one terminal pivot.

**Sum over blocks.** On a bad block use the deterministic bound $`nt`$. Hence its expected contribution to the maximum path cost, including both good and bad outcomes, is at most

```math
C n\left((q+L/t)(\sqrt{t\phi}+L)+t(t+1)^{-4}\right).
```

The maximum of a sum is at most the sum of maxima. Summing over dyadic $`t`$ gives, after division by $`n`$,

```math
O\big(1+q\sqrt{n\phi}+q\log^2(n+1)+\sqrt\phi\big),
```

since $`\sum L^2/t`$ and $`\sum L/\sqrt t`$ converge over these powers. Here $`\sqrt\phi\le1+q\sqrt{n\phi}`$. If $`n\phi\ge\log^4(n+1)`$ the logarithmic term is at most $`q\sqrt{n\phi}`$. Otherwise it is bounded by $`\log^6(n+1)/n=O(1)`$. This proves (1).

## 3. A linear median bound for log-concave noise

For each fixed $`\phi < 1/2`$ and every log-concave density bounded by $`\phi`$, we obtain

```math
\mathbb E F_P(X,\lceil n/2\rceil)=O_\phi(n)
\tag{2}
```

for the same pivot rules. The constant is uniform over these densities and shifts. This treats the fixed-width linear regime of [Theorem 3.1](https://arxiv.org/pdf/0904.3898#page=9). The argument in this section alone does not give the sharp dependence on $`1-2\phi`$ as the cap approaches the boundary. Sections 5 and 6 address that regime.

Let $`G,Q`$ be the raw CDF and quantile function. Choose $`\epsilon=(1/2-\phi)/2`$ and put

```math
I=[Q(1/2-\epsilon),\,1+Q(1/2+\epsilon)],\qquad
J=[Q(1/2-\epsilon/2),\,1+Q(1/2+\epsilon/2)].
```

For $`x\in I`$ and $`s\in[0,1]`$, the cap gives $`\epsilon\le G(x-s)\le1-\epsilon`$. In this region the densities $`f(x-s)`$ are all within a factor $`R=1/\epsilon`$ of one another. To see this, for two such arguments $`v < w`$ use

```math
\frac{1-G(w)}{f(w)}\le\frac{1-G(v)}{f(v)},\qquad
\frac{G(v)}{f(v)}\le\frac{G(w)}{f(w)}.
```

The first inequality follows by integrating the decreasing-in-$`v`$ ratio $`f(v+h)/f(v)`$ for $`h\ge0`$, by log-concavity. Use reflection for the second. The arguments are interior to the support, and these two inequalities bound the density ratio in both directions.

The sample median lies in $`J`$ except with probability $`O(e^{-c_\phi n})`$. At its left endpoint every shifted CDF is at most $`1/2-\epsilon/2`$, and at its right endpoint each is at least $`1/2+\epsilon/2`$. Apply a bounded independent sum inequality. Each of the two intervals of $`I`$ outside $`J`$ has probability at least $`\epsilon/(2R)`$ under **every** shifted density, by comparison with shift zero on the left and shift one on the right. With failure probability $`O_\phi(e^{-c_\phi t})`$ both contain prefix keys. Then any gap containing the median lies inside $`I`$, unless the median is already a prefix key, in which case no later pivots are needed.

On $`I`$ the raw mass of every interval empty of shifted prefix keys is $`O_\phi(L/t)`$ with failure probability $`O_\phi((t+1)^{-5})`$. For detail, partition $`I`$ into consecutive bins of raw mass $`8RL/t`$ and possibly one shorter final bin. Each full bin is hit by any given prefix observation with probability at least $`8L/t`$, by density comparison. Union over at most $`t`$ full bins, using independence. An interval missing every prefix key can intersect at most two partial bins and the possible remainder, unless some full bin was missed. The assertion is automatic if the prescribed mass exceeds one.

Conditioning only on the prefix as before, every gap contained in $`I`$ now has probability $`O_\phi(L/t)`$ for each later key. Simultaneously for these gaps, the counts in the block and after the prefix are $`O_\phi(L)`$ and $`O_\phi(nL/t)`$, respectively, by the same exponential bound as in §2. Thus the cost in the block is $`O_\phi(nL^2/t)`$ except on events of probability $`O_\phi((t+1)^{-4})`$. These are unconditional failure estimates. In particular we never condition the future keys on the event locating the median. Summing the dyadic bounds with the same $`nt`$ fallback proves (2).

## 4. What unimodality alone buys

For any **one fixed unimodal** density with cap below $`1/2`$, (2) still holds with an implied constant allowed to depend on the density. Indeed all the arguments $`x-s`$ used on $`I`$ lie in a compact subinterval of the interior of its support. A unimodal density with a monotone representative on either side of a mode is bounded below there by a positive constant, up to null sets. This supplies a finite ratio $`R`$ in the same proof.

Uniformity over the density is essential. At fixed cap $`1/4`$, take the nonincreasing density on its support given by

```math
f_n(x)=
\begin{cases}
1/4 & 0\le x\le 2,\\[3pt]
n^{-3} & 2 < x\le2+n^3/2,\\[3pt]
0 & \text{elsewhere}.
\end{cases}
```

This has connected support and is unimodal. Use odd $`n\ge3`$ and the shifts in the [fixed two-interval counterexample](smoothed.md#a-fixed-density-for-the-related-median-selection-claim). Couple the lower versus upper labels with exactly the same probabilities, keep the same lower values, and replace each upper raw value $`5+2U`$ by $`2+n^3 U/2`$ using the same independent uniform $`U`$. Except with probability at most $`n^{-2}`$ all new upper raw values exceed 3, above every shifted lower value. The proof there only uses the separation of the two labels and the lower keys, not the relative order of the upper keys. Discarding this event of failure costs at most $`n^2 n^{-2}=1`$ in its comparison lower bound. Thus first-pivot **median** selection can still require $`\Omega(n^{3/2})`$ expected comparisons over the class of unimodal densities of fixed cap $`1/4`$.

## 5. The critical cap for log-concave noise

At $`\phi=1/2`$ the upper bound for median selection becomes

```math
\mathbb E F_P(X,\lceil n/2\rceil)=O(n\log n)
\tag{3}
```

uniformly over log-concave densities and shifts, for the same rules. This order is attained for the first pivot by [uniform noise of width two, Theorem 3.1 and §3.4](https://arxiv.org/pdf/0904.3898#page=9). We again prove the bound for the first pivot. If $`\sup f\le 1/4`$, use §3 at cap $`1/4`$. Otherwise write $`m=Q(1/2)`$. We work with the continuous density on the interior of its support, choosing one-sided limits at finite support endpoints. All pointwise density bounds below can equivalently be read almost everywhere.

### A central density bound

The inequalities in §3 imply $`\sup f\le2f(m)`$, by using the upper tail ratio to the left of $`m`$ and the lower tail ratio to its right. Thus $`f(m)>1/8`$. We claim

```math
 f(x)\ge f(m)/e\ge c=1/(8e)
 \quad\text{on }[m-1,m+1].
\tag{4}
```

To prove the left half, put $`a=m-1`$. The support cannot start to the right of $`a`$, since the mass to the left of $`m`$ is $`1/2`$ and the density cap is $`1/2`$. If it starts at $`a`$, the density is $`1/2`$ throughout that unit interval. Otherwise $`a`$ is interior. Suppose $`f(a) < f(m)/e`$. A supporting line for the concave function $`\log f`$ at $`a`$ has slope $`\lambda>1`$ by the secant to $`m`$. Hence for all $`u`$,

```math
 f(a+u)\le\min(1/2,\,f(a)e^{\lambda u}).
```

Write $`b=\log(1/(2f(a)))>1`$. If $`b\ge\lambda`$, integrating the exponential up to $`u=1`$ bounds $`G(m)`$ by $`1/(2\lambda) < 1/2`$. If $`b < \lambda`$, integrate the minimum, switching at $`u=b/\lambda`$. This gives $`G(m)\le(1+(1-b)/\lambda)/2 < 1/2`$. Both are contradictions. Log-concavity between $`a`$ and $`m`$, and then reflection, prove (4).

### A short interval around the median

Choose $`h\in[m,m+1]`$ such that $`n^{-1}\sum_i G(h-s_i)=1/2`$, which exists by continuity and the two endpoint inequalities. Let

```math
 \delta=D\sqrt{\log(n)/n},\qquad T=\lceil K n\delta\rceil,
```

for sufficiently large absolute constants $`K,D`$. Take $`n`$ sufficiently large that $`\delta < 1/8`$ and $`T < n`$. Call an index good if its shifted density is at least $`c`$ throughout $`[h-2\delta,h+2\delta]`$.

There are at most $`2n\delta/c`$ indices that are not good. If $`h`$ is at least $`2\delta`$ from both ends of $`[m,m+1]`$, all indices are good by (4). If $`h < m+2\delta`$, then

```math
 c\,n^{-1}\sum_i s_i
 \le n^{-1}\sum_i\big(G(h)-G(h-s_i)\big)
 =G(h)-1/2\le\delta.
```

Here (4) applies throughout every integration interval. Thus at most $`2n\delta/c`$ shifts exceed $`1/2`$, and all others are good by (4). The case $`h>m+1-2\delta`$ is the reflection, replacing each shift by $`1-s_i`$.

Choose $`K\ge4/c`$. At least half the first $`T`$ positions and at least half of all positions are good. The following events hold together with failure probability $`O(n^{-4})`$ for large enough $`D`$.

* The sample median lies in $`[h-\delta,h+\delta]`$. At its endpoints the mean empirical CDF differs from $`1/2`$ in the required directions by at least $`c\delta/2`$, so Hoeffding's inequality applies.
* There is a prefix key in each of $`[h-2\delta,h-\delta]`$ and $`[h+\delta,h+2\delta]`$. A given interval is missed with probability at most $`\exp(-c\delta T/2)`$.
* The entire interval $`[h-2\delta,h+2\delta]`$ contains $`O(n\delta)`$ keys. Use the density cap and the exponential bound from §2.

As a result any search for the sample median continuing beyond the prefix has at most $`O(n\delta)`$ active keys left by the gap property. Even quadratic remaining work is $`O(n\log n)`$.

### Early pivots

Within the first $`T`$ positions, the expected number of keys in $`[h-\delta,h+\delta]`$ is at most $`T\delta=O(\log n)`$. On the event locating the median, each pivot below this interval is a record among all values below the fixed threshold $`y=h-\delta`$, scanning in input order. Indeed any earlier key between it and $`y`$ would still be in its current rank interval and would have been taken first. Likewise every pivot above the interval is a decreasing record above $`h+\delta`$.

Here is a bound of $`O(\log n)`$ for the expected total of these records, without conditioning on the median. For the lower ones put

```math
 v_i=y-s_i,\qquad \lambda_i(z)=f(v_i-z),\qquad
 A_i(z)=\int_0^z\lambda_i(u)\,du,\qquad z>0 .
```

Then $`\lambda_i(z)\le 2e A_i(z)/z`$. In fact if $`v_i\le m`$, the segment $`[v_i-z,v_i]`$ lies between $`v_i-z`$ and $`m`$, so log-concavity and $`f(m)\ge\sup f/2`$ bound the density throughout it below by $`f(v_i-z)/2`$. If $`v_i>m`$, use $`v_i\le m+1`$ and (4) at $`v_i`$ instead, giving the factor $`1/(2e)`$. Both arguments are trivial if $`f(v_i-z)=0`$.

By independence the expected number of lower records is

```math
 \int_0^\infty\sum_{i=1}^T
 \lambda_i(z)\prod_{j < i}(1-A_j(z))\,dz.
```

On $`[1/n,n]`$ the integrand is at most $`2e/z`$ since $`\sum_i A_i\prod_{j < i}(1-A_j)\le1`$ by telescoping. Below $`1/n`$ the bound $`T/2`$ suffices. Above $`n`$ bound the contribution by $`T G(m+1-n)=O(1)`$, since the lower tail ratio in §3 gives $`f(v)/G(v)\ge 2f(m)`$ for $`v\le m`$ in the support, hence $`G(m-r)\le e^{-2f(m)r}/2`$ for $`r\ge0`$. Reflecting the variables gives the upper record estimate as well, because $`h+\delta\ge m`$.

In all, the expected prefix cost on the good event is at most $`n`$ times $`O(\log n)`$, and the failed event costs at most $`n^2`$ times its probability. Together with the quadratic bound after the prefix this proves (3).

## 6. Sharp dependence as the width approaches two

In fact §§3 and 5 yield a uniform crossover law. For $`0 < \phi\le1/2`$ put $`\eta=1-2\phi`$ and $`A=\min(n,1/\eta)`$ with $`1/0=+\infty`$. For **every** stable rule choosing a pivot between the two current endpoint values, the worst expected number of partition comparisons for median selection, over shifts and common log-concave noise densities bounded by $`\phi`$, is

```math
\Theta\big(n\log(1+A)\big).
\tag{5}
```

The constants are absolute. Uniform noise of width $`d=1/\phi`$ suffices for the lower bound. Thus (5) also gives the sharp dependence for that particular noise law, with $`1/\eta=d/(d-2)`$ for $`d>2`$. The [published upper bound, Lemma 3.4](https://arxiv.org/pdf/0904.3898#page=11) gives a linear estimate when the width stays bounded away from two. Here the width is allowed to approach two at any rate, including equality.

### Upper bound

As before it is enough to prove this for the first pivot. If $`\eta=0`$ use §5. When $`\eta`$ is bounded below by an absolute positive constant use §3 at the corresponding fixed cap. If $`\sup f\le1/4`$ use §3 at cap $`1/4`$. Thus take $`\eta>0`$ sufficiently small and $`\sup f>1/4`$. For $`n\le\eta^{-6}`$ the bound (3) suffices since $`\log n\le6\log(1+A)`$. Suppose henceforth $`n>\eta^{-6}`$.

Apply (4) after multiplying the raw variable by $`2\phi`$. Its new density cap is $`1/2`$, and its supremum still exceeds $`1/4`$. Scaling the ratio in (4) back gives $`f\ge f(m)/e\ge c`$ on $`[m-1/(2\phi),m+1/(2\phi)]`$. Since $`1/(2\phi)\ge1+\eta`$, every shifted density is at least $`c`$ throughout $`[h-\eta,h+\eta]`$, for the same population median $`h`$ as in §5.

Let $`T`$ be the least power of two at least $`\eta^{-2}`$ and take $`\delta=D\sqrt{\log(n)/n}`$ as in §5. We have $`T < 2\eta^{-2} < n`$, $`\delta\le\eta/4`$ and $`T\delta=O(1)`$, using $`n>\eta^{-6}`$ and the decrease of $`(\log n)/n`$. The sample median differs from $`h`$ by at most $`\delta`$ except with probability $`O(n^{-4})`$. In the first $`T`$ positions the expected number in this short interval is $`O(T\delta)`$. The record argument at the end of §5 bounds the expected number of possible outside pivots on the median event by $`O(1+\log T)`$, using $`1/T,T`$ instead of $`1/n,n`$ as the two integration cutoffs. Charge $`n`$ per pivot. The failed median event costs at most $`n^2`$ times its probability over the whole algorithm.

For each subsequent doubling block with $`t\ge T`$, except with probability $`2e^{-c\eta t/2}`$ both shoulders $`[h-\eta,h-\eta/2]`$ and $`[h+\eta/2,h+\eta]`$ contain a prefix key. Thus any active gap for the median lies in the interval of common lower density. Simultaneously every prefix gap contained in this interval has length $`O(\log(t+1)/t)`$ with failure probability $`O((t+1)^{-5})`$. Indeed use bins of length $`8\log(t+1)/(ct)`$, with one possible shorter bin. The chance any given full bin is missed is at most $`(t+1)^{-8}`$, as in §3. The density cap and the conditional count bounds of §2 then bound the cost by $`O(n\log^2(t+1)/t)`$ except with another failure probability $`O((t+1)^{-5})`$.

Use the $`nt`$ fallback on these block failures. Their extra expected cost summed over the blocks is $`O(n)`$, since even summing over **all** integers $`t\ge T`$ gives

```math
\sum_{t\ge T} t e^{-c\eta t/2}
\le e^{-c\eta T/4}\sum_{t\ge1}t e^{-c\eta t/4}
=O\big(e^{-c/(4\eta)}\eta^{-2}\big)=O(1).
```

The ordinary block costs are summable over powers of two. Together with $`1+\log T=O(\log(1+A))`$ this proves the upper bound in (5).

### Lower bound for every endpoint rule

Use uniform raw noise of width $`d=1/\phi`$. Put

```math
 t=\left\lfloor\frac{\min(\sqrt n,1/\eta)}{20}\right\rfloor,
 \qquad y=d\left(\frac12+\frac4{\sqrt n}\right).
```

It suffices to treat $`t`$ above a fixed large absolute constant. Otherwise $`A`$ is bounded by an absolute constant and the first partition suffices. For large $`t`$, $`\log t\asymp\log(1+A)`$ since $`\min(\sqrt n,1/\eta)\ge\sqrt A`$.

Give the first and last $`t`$ positions shift one and all others shift zero. Call the two end segments the arms, each read from its outer end inward. Consider the event on which all arm keys exceed $`y`$ and at least $`\lceil n/2\rceil`$ interior keys are below $`y`$. The two requirements are independent. Each arm key fails with probability $`\eta/2+4/\sqrt n`$, and $`2t(\eta/2+4/\sqrt n)\le 9/20`$. The mean number of interior keys below $`y`$ is $`(n-2t)(1/2+4/\sqrt n)\ge n/2+3\sqrt n`$ for large $`n`$, giving the second requirement with probability bounded away from zero by Chebyshev's inequality. Hence the joint event has probability bounded below by an absolute constant.

Condition on this event. The two arms are still independent lists of i.i.d. uniforms on $`(y,d+1)`$. Rescale these values to $`(0,1)`$. As long as both arms have surviving keys, the pivot lies above $`y`$, the median stays in the child of smaller values, and every interior key below $`y`$ remains. Each partition therefore costs at least $`\lceil n/2\rceil`$ comparisons. In each arm, survival is exactly the condition of falling below the current upper cutoff, initially 1 in rescaled units.

The fastest possible decrease of the cutoff is obtained by taking the **smaller** endpoint at each step. Indeed the first value of an arm below a cutoff is nondecreasing in the cutoff whenever defined. Taking the minimum over arms retains that monotonicity. Inductively, as long as both arms survive for the greedy rule, they survive for every allowed rule and the latter's cutoff is at least the greedy cutoff. This comparison is pathwise and permits the rule to use information from the whole list.

Extend each arm independently by infinitely many uniforms. For the greedy process on these infinite arms, the ratios of successive cutoffs are independent copies of $`V=\min(U_1,U_2)`$ for two independent standard uniforms. At a step both exposed values are discarded, since the smaller is chosen. The unread parts of the arms are fresh independent sequences. The first value in each below the new cutoff is uniform below it, independently between arms and after rescaling independently of the past. This proves the ratio assertion by induction.

Since $`\mathbb E[-\log V]=3/2`$ by integration, for $`k=\lfloor(\log t)/10\rfloor`$ the infinite-arm cutoff after $`k`$ steps is at least $`t^{-1/2}`$ with probability at least $`7/10`$, by Markov's inequality. Also with failure probability at most $`2e^{-\sqrt t}`$ each finite arm contains a value below $`t^{-1/2}`$. On their intersection the finite greedy process agrees with the infinite one through those steps, because both finite arms have eligible values at every preceding cutoff. All allowed rules consequently pay $`\Omega(n\log t)`$ on an event of probability bounded away from zero. This proves (5).

## 7. The other side of the transition

For $`\phi>1/2`$ write $`d=1/\phi`$, $`\tau=1-d/2`$. In exactly the same worst-case model as (5), the answer is

```math
\Theta\left(n\left[\log n+\tau\min\left(n,\sqrt{n/d}\right)\right]\right).
\tag{6}
```

Again uniform noise already attains the lower bound for every allowed pivot rule. Together (5) and (6) describe both sides of the change at width two. Compare [Fouz et al., Theorem 3.1 and Lemma 3.2](https://arxiv.org/pdf/0904.3898#page=9) for the fixed-width first-pivot bounds.

### Upper bound near the transition

When $`\tau`$ is bounded below by an absolute positive constant, (1) and the quadratic ceiling suffice. Suppose $`\tau`$ is sufficiently small, so $`\phi\le1`$. We can take $`\sup f>1/4`$ by §3. As in §6, scaling the ratio in (4) gives $`f\ge c`$ on $`[m-r,m+r]`$ for $`r=1/(2\phi)=1-\tau`$. The ratio to the median density in (4) uses only the rescaled cap. The absolute lower bound follows from the unscaled inequality $`f(m)\ge\sup f/2>1/8`$. Choose $`h`$ and $`\delta`$ as in §5. Put $`w=\tau+\delta`$ and $`T=\lceil Knw\rceil`$ for a large absolute constant $`K`$. It suffices to consider $`\tau`$ small enough and $`n`$ large enough that $`T < n`$ and $`\tau+2\delta < 1/4`$.

Once again at least half of the first $`T`$ positions and half of all positions have shifted density at least $`c`$ throughout $`[h-2\delta,h+2\delta]`$. Indeed if $`h`$ is at distance at least $`\tau+2\delta`$ from both ends of $`[m,m+1]`$ all indices qualify. If $`h < m+\tau+2\delta`$, each shift exceeding $`1/2`$ contributes at least $`c/2`$ to $`G(h)-G(h-s_i)`$ by integrating over $`[h-1/2,h]`$. The average difference is at most $`\phi(\tau+2\delta)\le2w`$. Thus at most $`4nw/c`$ shifts exceed $`1/2`$, and the others qualify. The opposite end follows by reflection. Take $`K\ge8/c`$.

The three high-probability estimates of §5 therefore still hold, with the count estimate using $`\phi\le1`$. In particular the sample median is in $`[h-\delta,h+\delta]`$ and the cost after the prefix is $`O(n\log n)`$ except with probability $`O(n^{-4})`$.

Before the end of the prefix, any pivots outside $`[h-w,h+w]`$ on this event belong to the two record processes of §5 at these wider cutoffs. The record proof still applies. Since $`m\le h\le m+1`$ and $`w=\tau+\delta`$, we have $`h-w\le m+r`$ and $`h+w\ge m+1-r=m+\tau`$. In particular a lower-record argument $`v_i`$ above $`m`$ now lies in $`[m,m+r]`$, and the reflected statement holds for upper records. The expected number of these possible pivots is $`O(\log n)`$.

The pivots **inside** the wider interval are contained in an increasing and a decreasing subsequence of the first $`T`$ positions, plus possibly one terminal pivot. By the simplex calculation of §2, the probability of a monotone subsequence of length $`j`$ in the interval in either specified direction is at most

```math
\left(\frac{2e^2 T\phi w}{j^2}\right)^j.
```

Summing this bound past a large constant times $`1+\sqrt{Tw}`$ and using the trivial probability bound before that gives expected length $`O(1+\sqrt{Tw})=O(1+\tau\sqrt n+\sqrt{\log n})`$. Charging $`n`$ per pivot gives (6) from above. This proof uses the first pivot, followed by the deterministic comparison of §1.

### Two lower bounds with uniform noise

First, the $`n\log n`$ lower bound of §6 applies for every $`d < 2`$ too. Take $`t=\lfloor\sqrt n/20\rfloor`$ and the same $`y=d(1/2+4/\sqrt n)`$. The chance that an arm key fails to exceed $`y`$ is now at most $`4/\sqrt n`$, while the interior estimate is unchanged. Conditional on success the arm uniforms are on $`(\max(1,y),d+1)`$, which we rescale to $`(0,1)`$. If the pivot is between the endpoints it is still in this rescaling interval whenever both arms survive. The same greedy argument proves the bound.

For the second lower bound use a different input. Take $`t=\lfloor n\tau/40\rfloor`$ positions on each end as arms. On both arms the shifts increase from the outside inward on the grid $`jW/t`$, $`0\le j < t`$, with $`W=\tau/4`$. Give all interior keys shift one. Put

```math
 B=\tau\min(n,\sqrt{n/d}),\qquad
 H=640\max(1/n,\sqrt{d/n}).
```

It suffices to consider $`B`$ greater than a sufficiently large absolute constant, since otherwise the first partition suffices for this term. Then $`t\ge n\tau/80`$ and $`W/H=B/2560`$ is large.

Every arm value is below $`y=d+\tau/2`$. The probability an interior value exceeds $`y`$ is $`\min(1,1/2+\tau/(2d))\ge1/2+\tau/4`$. Among the $`n-2t`$ interior keys the expected number exceeding $`y`$ is at least $`n/2+n\tau/5`$. With probability bounded below by an absolute constant more than half of **all** keys are such interior keys, by Chebyshev's inequality. Indeed $`n\tau^2`$ is large when $`B`$ is large, since for $`d\ge1`$ one has $`B\le\tau\sqrt n`$ and for $`d < 1`$ one has $`\tau>1/2`$. On this event the median is above $`y`$.

Partition $`[0,W]`$ from the left into complete blocks of width $`H`$, ignoring the remainder. In each block starting at $`u`$, look in its first quarter for an arm key with noise at least $`d-H/4`$. There are at least $`nH/80-1`$ candidate positions per arm by the grid spacing. Their individual success probability is $`\min(1,H/(4d))`$. Thus the probability of success on **both** arms is bounded below by an absolute constant, since $`nH\ge640`$ and $`nH^2/d\ge640^2`$. In each successful block mark one such pair. The expected number of pairs is $`\Omega(W/H)=\Omega(B)`$, independently of the interior event.

While any intact pair remains, consider the earliest such block. Both current endpoints are arm keys with shifts at most $`u+H/4`$, by order preservation. Hence the pivot is at most $`u+H/4+d`$ and below $`y`$. Every marked key in every later block is at least $`u+H+d-H/4`$, strictly larger than this pivot. On the interior event the larger-value child retains all the designated interior keys, and at most the earliest intact pair can break. The path cannot stop while a pair remains. Thus there are at least as many partitions as marked pairs, each costing at least $`n/2`$ comparisons. Taking expectations gives $`\Omega(nB)`$, as required. The two inputs suffice because the maximum of their bounds is at least half the sum.

## 8. A limit of the greedy comparison

The [finite check](../code/noise_domination.py) minimizes the cost separately for each target over all admissible endpoint rules, for all permutations through size eight. It also counts the cost of the greedy choices from §6, stopping when the endpoints cease to be strictly on their **initial** side of the target. The [computed minimum](../results/noise-domination.txt) always covers that charge. The pathwise argument in §6 explains why the cutoff can only move faster for the greedy choice while both arms survive.

Continuing the charge when both endpoints move to the other side can fail. In zero-based ranks take the list $`(0,5,2,4,3,6,1)`$ and target 4. Always choosing the nearer endpoint while both endpoints are on the same side charges $`6+4+2=12`$ for pivots 1, 5 and 3. An allowed rule picks 0 first and then 4 between the new endpoints 5 and 1, spending only $`6+5=11`$. This change of sides never occurs during the charged part of the two-arm construction.

## 9. A fixed target already attains the worst order

[Fouz et al., proof of Theorem 5.1](https://arxiv.org/pdf/0904.3898#page=18) already use two sloping ends with a high central block for the median-of-three lower bound. We adapt that construction to the marked pairs of §7. This gives a direct proof for every pivot rule between the endpoints, with the maximum key as the target for every width. Fix $`d=1/\phi>0`$ and use independent uniform noises on $`[0,d]`$. Set

```math
B=\min\{n,\sqrt{n/d}\},\qquad H=640/B,\qquad
t=\lfloor n/40\rfloor,\qquad W=1/4.
```

The first partition costs $`n-1`$, which suffices if $`B < 5120`$. Otherwise $`t\ge n/80`$ and $`W/H=B/2560\ge2`$. Place $`t`$ keys on each end with shifts $`jW/t`$, $`0\le j < t`$, read from the outside inward. All interior keys have shift one. Call an interior key above $`d+1/2`$ an anchor. Its value exceeds every arm value, and the number $`A`$ of anchors satisfies

```math
\mathbb E A=(n-2t)\min\{1,1/(2d)\}\ge(19/40)nq.
```

In each complete width-$`H`$ block of $`[0,W]`$ starting at $`u`$, seek one key from each arm with shift in $`[u,u+H/4)`$ and noise at least $`d-H/4`$. Mark one pair if both exist. Each arm has at least $`nH/80-1\ge7nH/640`$ candidates, each successful with probability $`\min(1,H/(4d))`$. If this probability is below one, the expected number of successes per arm in the block is at least $`7nH^2/(2560d)\ge7\cdot640^2/2560`$. Independence and the bound $`(1-p)^m\le e^{-mp}`$ therefore give an absolute positive lower bound for success on both arms. There are $`\lfloor W/H\rfloor`$ complete blocks. The number $`J`$ of marked pairs satisfies $`\mathbb E J=\Omega(B)`$ and is independent of $`A`$.

On every realization, $`F_P(X,n)\ge AJ`$. This is automatic if there is no anchor. Otherwise, while an intact pair remains, let $`u`$ be the start of the earliest block with such a pair. By stability the current endpoints precede or coincide with those two keys in the inward order. Their values are at most $`d+u+H/4`$. Every marked key in a later block is at least $`d+u+3H/4`$. Thus the pivot lies below all anchors and all later marked keys. Searching for the maximum retains them in the larger-value child. At most one intact pair can break per partition, and each such partition compares the pivot with every anchor. The path cannot terminate while a pair survives. This proves the deterministic bound for any allowed pivot choice.

Taking expectations gives $`\Omega(nqB)`$, which together with the first partition proves §1. This construction works even when anchors are rare. It uses their expected number directly.

The [finite check](../code/noise_domination.py) tests the deterministic charge on permutations through size eight. It uses each feasible common arm length, takes interior keys above both arms as anchors and forms successive pairs whose two values exceed both preceding arm prefixes. It compares their charge with the minimum cost over all admissible strategies for the maximum. These [counts](../results/noise-domination.txt) test the path argument only.
