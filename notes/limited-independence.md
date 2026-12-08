# How many independent pivot choices are needed?

**Research note, 7 December 2026.** The three-wise upper bound below is a proposed proof for review. The pairwise lower bound is a deduction from a classical min-wise hashing example. It is included to avoid repeating an apparent gap from a results table. No priority claim is intended.

## Status by model

[Knudsen and Stöckel, ESA 2015, Table 2](https://arxiv.org/pdf/1502.05729#page=6), [§6](https://arxiv.org/pdf/1502.05729#page=12) and Appendix A.1 analyze two fixed priority schedules on $`n`$ distinct keys. In Setting 1, precompute $`n`$ uniform key indices with replacement, process the pivots in this order, then clean up any remaining keys. In Setting 2, assign continuous uniform priorities to the keys and process them in increasing order. The independence assumption applies to the individual indices or priorities. Complexity below is the supremum of expected key comparisons over admissible laws and inputs fixed before the randomness. [Kesselheim and Mehlhorn, Lecture 13, §7.1](https://www.mpi-inf.mpg.de/fileadmin/inf/d1/teaching/summer16/random/LimitedRandomness.pdf#page=7) explicitly ask whether two or three independent coordinates suffice.

| Independence | Expected comparisons in either setting | Evidence |
|---|---|---|
| One-wise | $`\Theta(n^2)`$ | A random cyclic shift of sorted pivots, or the same shift realized by continuous priorities, leaves a sorted run of length at least $`n/2`$. |
| Pairwise | $`\Theta(n\log^2 n)`$ | Their upper bound, rederived below, and the affine example. |
| Three-wise | $`\Theta(n\log n)`$, proposed | The monotone-chain argument below would close the gap in Table 2. |
| Four-wise or higher | $`\Theta(n\log n)`$ | Their four-wise upper bound and the usual comparison lower bound. |

I found no earlier resolution of the three-wise gap in targeted searches on limited independence, min-wise hashing and treaps. A separate question in their §6 concerns directly generating a pivot in the current recursive subarray, whose size depends on earlier choices. The implications above require a precomputed global schedule. The pairwise example does not transfer automatically to that adaptive model. For a later use of the four-wise analysis see [Lin, Luo and Woodruff, ICML 2022, Theorem 3.15](https://proceedings.mlr.press/v162/lin22f/lin22f.pdf).

### The exact schedule convention

Relabeling the fixed input by sorted rank preserves the required independence. The first draw of a key makes it a pivot in its current unresolved rank interval. A repeat is a no-op. Append any ordering of the missed keys, possibly determined by the entire schedule, to implement ordinary Quicksort cleanup in the remaining intervals. Count a singleton as a zero-comparison pivot when its turn comes. This convention has no effect on comparisons. In Setting 2 ties have probability zero under pairwise independence. The one-wise example also has no ties, using priorities $`\{B+i/n\}`$ with a common continuous uniform $`B`$. For the one-wise row we restrict to almost-surely executable pivot orders.

For ranks $`i<j`$, the first pivot in $`[i,j]`$ decides the comparison. Earlier outside pivots keep all of $`[i,j]`$ together. An interior pivot then separates the endpoints forever, whereas an endpoint pivot compares them immediately. Equivalently, assign first-hit times to all keys including cleanup. The pair compares exactly when the minimum time on $`[i,j]`$ occurs at an endpoint. In particular repetitions never create another comparison. Every completed schedule gives a binary search tree whose total depth is the comparison count. Since fewer than $`2^d`$ vertices can occur at depths below $`d`$, every such tree has total depth $`\Omega(n\log n)`$.

## A min-wise example gives many comparisons simultaneously

The key antecedent is [Broder, Charikar, Frieze and Mitzenmacher, *Min-Wise Independent Permutations*, Theorem 11](https://www.cse.iitb.ac.in/~soumen/readings/papers/BroderCFM2000minwise.pdf#page=20). They analyze the minimum of an affine permutation on consecutive integers using Farey fractions. The useful point for Quicksort is that the same law biases the left endpoint of **every translated interval**, at many scales. Here is a lower-bound-only proof, with an early-arrival condition for Setting 1.

Number the keys by sorted rank $`0,\ldots,n-1`$. In Setting 2 use $`Z_i=\{Ai+B\}`$ with $`A,B`$ independent uniform on $`[0,1)`$ and braces denoting fractional part. For distinct $`i,j`$, $`Z_i`$ is uniform independent of $`A`$ and $`(j-i)A`$ modulo one is uniform. So the priorities are pairwise independent.

Take ranks $`i,i+m`$. They compare whenever $`Z_i`$ is the smallest priority on their inclusive interval, because no earlier pivot can separate them. For each reduced fraction $`a/q`$ in $`[0,1)`$ with $`q\le m`$, consider

```math
a/q\le A < a/q+1/(2qm),\qquad 0\le Z_i<1/(2q).
```

For $`1\le j\le m`$, the fractional part of $`ja/q`$ is at most $`1-1/q`$. The increase to $`jA`$ is less than $`1/(2q)`$, so adding $`Z_i`$ causes no wrap. Except on a null set all $`Z_{i+j}>Z_i`$. The slope intervals are disjoint since distinct reduced fractions with denominators $`q,q'`$ are separated by at least $`1/(qq')`$. Thus the comparison probability is at least

```math
\frac{1}{4m}\sum_{q\le m}\frac{\varphi(q)}{q^2}
=\Omega(\log(m)/m),
```

where $`\varphi`$ is Euler's totient. For a direct bound, among ordered pairs of integers from 1 to $`t`$, the proportion sharing a prime factor is at most $`\sum_{d\ge2}d^{-2}<1`$. Thus $`\sum_{q\le t}\varphi(q)\gg t^2`$ by symmetry, and summation by parts gives the logarithm. Summing over $`m\le n/2`$ and all $`n-m`$ positions proves the claimed lower bound.

## Precomputed discrete draws

For a prime $`P`$ take $`Y_t=Ut+V\pmod P`$, $`0\le t<P`$, with independent uniform field elements $`U,V`$. The draws are pairwise independent, including the possibility $`U=0`$. Conditional on $`U\ne0`$ the order is a permutation, and the time of key $`i`$ divided by $`P`$ is $`\{Ai+B\}`$ with $`A`$ uniform on the nonzero $`1/P`$ grid and $`B`$ independently uniform on the entire grid. This follows by inverting the affine map.

Use the preceding rectangles only for $`2\le q\le m\le\sqrt P/4`$. Each slope interval has length at least $`8/P`$ and contains at least half its length times $`P`$ grid points. Each allowed starting priority interval has at least the same constant-fraction guarantee. The argument applies without ties and forces the left key to arrive in the first half of the permutation. Hence the lower bound holds up to absolute factors using only these early comparisons. Summing over this shorter range of $`m`$ still yields $`\Omega(P\log^2 P)`$.

For arbitrary large $`n`$ choose a prime $`n/2<P\le n`$ by Bertrand's postulate. Use the first $`P`$ consecutive ranks for the construction. Independently label each of the $`n`$ draw positions as belonging to this block with probability $`P/n`$. Fill the first $`P`$ block positions that occur from the affine stream, in order, any extra block positions by fresh independent uniform block draws, and all nonblock positions by fresh uniform draws from the complement. Conditional on the labels, any two positions are independent and uniform on their respective blocks. Averaging over independent labels makes them independent uniform draws over all $`n`$ ranks. With probability tending to one there are at least $`P/2`$ block positions by Chebyshev's inequality, independently of the affine stream. Outside pivots cannot separate two block ranks, and later cleanup cannot undo a comparison. This proves the lower bound for all large $`n`$.

## Three-wise independence via monotone chains

**Proposed theorem.** Under three-wise independence, in either precomputed setting the expected number of comparisons is $`O(n\log n)`$. The key is to count only pivots that can actually compare with a fixed target. Counting every early draw from a neighboring block would lose the geometric constraint used below.

### A grid observation

Partition a rectangle by $`s`$ rows and $`s`$ columns, using disjoint consecutive intervals in each coordinate. Suppose that among all points of a finite configuration in this rectangle we mark a chain, increasing in the first coordinate and decreasing in the second. The same argument works if either direction is reversed. The chain meets at most $`2s-1`$ cells since crossing to a new cell advances a row or column index monotonically. Write $`T`$ for the number of unordered triples of distinct points of the **full** configuration lying in a common cell. The chain length is at most

```math
4s+T,
```

because a cell with $`h`$ points contributes at most $`h\le 2+\binom h3`$. This holds for any selection rule for the chain, even if it sees the entire configuration.

### Continuous priorities, Setting 2

Fix a target key, say rank $`i`$, and count comparisons where a key to its right is the pivot and $`i`$ is the nonpivot. For each dyadic $`m=1,2,4,\dots`$ consider candidate ranks $`A`$ at distances $`m,\ldots,2m-1`$ to the right, truncating at the input boundary. Ignore empty blocks. The case $`m=1`$ costs at most one. For $`m\ge2`$, all $`m-1`$ ranks at distances $`1,\ldots,m-1`$ form the intervening block $`B`$.

Process pivots in increasing priority. After a pivot in $`A`$ compares with $`i`$, every later pivot from $`A`$ that compares with $`i`$ must be closer to $`i`$. So the relevant points (priority, distance) form a decreasing chain. Furthermore, if there is any such point of priority at least $`t`$, no key of $`B`$ has priority below $`t`$. An earlier intervening pivot would have separated the pair. This is a necessary condition even when the target itself or another key has already been processed.

The number of priorities from $`A`$ below $`1/m`$ has expectation at most one. For each remaining dyadic window $`[t,2t)`$ with $`t=2^j/m`$, $`j\ge0`$ and $`t<1`$, write $`L=mt=2^j`$. The event $`E`$ that all $`B`$ priorities are at least $`t`$ has probability $`O(1/L)`$, since the count below $`t`$ has mean $`(m-1)t\ge L/2`$ and variance at most its mean by pairwise independence.

Set $`s=\lceil L^{4/5}\rceil\le m`$. Partition the full block of $`m`$ candidate distances into $`s`$ consecutive groups of at most $`\lceil m/s\rceil`$ distances, keeping any empty part due to truncation. Split the priority window into $`s`$ equal intervals. For a given cell, three-wise independence bounds its expected count of unordered triples by

```math
\binom{\lceil m/s\rceil}{3}(t/s)^3=O(L^3/s^6).
```

Sum over $`s^2`$ cells. The number of relevant comparisons in this window is at most $`4s\mathbf 1_E+T`$ by the grid observation, since it vanishes outside $`E`$. In particular **no conditional independence given $`E`$ is needed**. Its expectation is bounded by

```math
O(s/L+L^3/s^4)=O(L^{-1/5}).
```

Summing the geometric series over $`j`$ gives $`O(1)`$ per distance block. There are $`O(\log n)`$ blocks on each side. Summing over targets counts each comparison exactly once.

### Draws with replacement, Setting 1

Index the draws by times $`0,\ldots,n-1`$. Use the same rank blocks and chain condition, with time in place of priority and ignoring repeated draws that cannot be new pivots. All points, including repetitions of a rank at distinct times, may be used for the triple bound. The initial window $`[0,t_0)`$ for $`t_0=\lceil n/m\rceil`$ contains in expectation at most $`t_0 m/n\le2`$ draws from $`A`$. For subsequent windows $`[t,2t)`$, $`t=2^jt_0<n`$, truncate at $`n`$ and put $`L=tm/n\ge 2^j`$. The probability of no draw from $`B`$ before time $`t`$ is $`O(1/L)`$ by the same variance argument.

Now $`s=\lceil L^{4/5}\rceil\le\min(m,t)`$. Split the full window of $`t`$ possible times and the $`m`$ candidate distances into $`s`$ groups per axis as before. Each cell has expected triple count at most

```math
\binom{\lceil t/s\rceil}{3}\left(\frac{\lceil m/s\rceil}{n}\right)^3=O(L^3/s^6)
```

by three-wise independence of the draws. The identical summation proves $`O(\log n)`$ expected comparisons per target in the precomputed phase.

In cleanup a candidate in $`A`$ can still compare with the target only if no draw hit $`B`$ during the entire first phase. Its probability is $`O(1/m)`$ by pairwise independence. Even charging all $`m`$ candidates on this event costs $`O(1)`$ in expectation per block for ordinary Quicksort cleanup. This completes the argument. It bounds **key comparisons** and assumes the global pivot implementations of the cited paper, without charging unrelated costs of generating random variables.

### Cross-check using only pairwise independence

One can also recover the earlier $`O(n\log^2 n)`$ upper bound for both models from the same windows, with no triples. Write $`H`$ for the full number of candidate points in a window, including repeated draws in Setting 1. It is a sum of pairwise independent indicators with mean $`\mu\le L`$ and variance at most $`L`$. The number of actual comparisons is bounded by $`H\mathbf 1_E`$. Without assuming any independence between $`E`$ and $`H`$, Cauchy–Schwarz gives

```math
\mathbb E[H\mathbf 1_E]\le \mu\Pr(E)+\sqrt{\mathrm{Var}(H)\Pr(E)}=O(1).
```

There are $`O(\log n)`$ windows per block and $`O(\log n)`$ blocks per target. The initial window and cleanup charges above already use at most pairwise independence. The [adversarial audit](../audit/limited-independence.md) records the model checks and finite tests.

## Partial bound for adaptive pivot indices

Consider a different model. At step $`t`$ take the largest remaining subarray (breaking ties deterministically), of size $`m`$, and select its element in position $`1+\lfloor m U_t\rfloor`$. The $`U_t`$ are $`k`$-wise independent continuous uniforms. The first $`k`$ steps have exactly the independent law even on adversarial input. After that their dependence on the subarrays can be arbitrary.

A general upper bound in this scheduling model is $`O(n\log(k+1)+n^2/k)`$ for $`1\le k\le n`$. To see this, keep even singleton lists until processed, and write $`S_t`$ for the sum of squares of all remaining sizes after $`t`$ steps and $`m_t`$ for the largest. For $`t<k`$, a uniform split of size $`m_t`$ has expected child square sum $`(m_t-1)(2m_t-1)/3\le 2m_t^2/3`$. Thus $`s_t=\mathbb E S_t`$ satisfies

```math
s_{t+1}\le s_t-\tfrac13\mathbb E m_t^2\le s_t-s_t^2/(3n^2),
```

because $`S_t\le n m_t`$. Taking reciprocals gives $`s_t\le 3n^2/(t+3)`$. Over each block of steps $`t=j,\ldots,\min(2j-1,k-1)`$ the expected sum of sizes is at most $`\sqrt{3j s_j}=O(n)`$ by Cauchy–Schwarz and telescoping. Sum over powers of two and include the root. The entire remainder costs at most $`S_k/2`$ comparisons even with worst possible pivots. This gives the claimed estimate, which is optimal in order for $`k\ge n/\log n`$.

It does not decide the case of constant $`k`$ or a prescribed depth-first schedule. In particular, the chain proof uses an empty rank interval in the **global** priority order. A time-indexed random fraction has no fixed global rank before its subarray is known.

The [adaptive follow-up](pivot-progress.md) proves a proposed pairwise threshold for largest-first on monotone inputs and constructs bad laws at every fixed independence level for a stable depth-first schedule consuming draws on singletons. The traversal and input restrictions are essential to the respective arguments.
