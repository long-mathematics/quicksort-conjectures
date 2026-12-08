# Matching lower bound for first-middle-last median-of-three sorting

**Proposed proof, 8 December 2026.** The [upper bound](noise-progress.md) treats any stable rule whose pivot lies between the current endpoint values. The lower bound below uses the actual **middle position**, as specified in [Fouz et al., §1.1](https://link.springer.com/content/pdf/10.1007/s00453-011-9490-9.pdf#page=3). It strengthens the [simpler two-arm construction](smoothed.md#first-middle-last-median-of-three) for that particular rule. The [deterministic band lemma](bands.md) allows an arbitrary third position, so its scope is wider.

## Claim

Let $`X_i=s_i+\xi_i`$, with fixed $`s_i\in[0,1]`$ and i.i.d. noise of common density at most $`\phi`$. For $`n\ge2`$ the supremum of the expected partition comparison count over all such shifts and densities is

```math
\Theta\big(n\log n+\min\{n^2,n\sqrt{n\phi}\}\big).
```

The implied constants are absolute. The upper bound is in the [companion note, §§1–4](noise-progress.md). The baseline lower bound follows from the minimum total depth of a binary tree on $`n`$ keys. It remains to force the second term.

## Construction and a regularity event

Use a two-arm input and the same intervals as in the [first-pivot construction](noise-progress.md#3-sharp-unrestricted-first-pivot-lower-bound). Set

```math
s_i=\frac{2\min(i-1,n-i)}n,\quad
M=\left\lceil4\sqrt{n/\phi}\right\rceil,\quad m=n/M,\quad
w=\frac1{M\phi}\le\frac1{16m}.
```

The last inequality uses $`M^2\phi\ge16n`$. The two arms are positions up to $`\lfloor n/2\rfloor`$ and all later positions. Their deterministic shifts increase on the left and decrease on the right. For the construction, assume $`m`$ exceeds a sufficiently large absolute constant. Place density $`\phi`$ on the disjoint intervals $`[3b,3b+w]`$, $`0\le b < M`$, and zero elsewhere. Indeed $`n m\asymp\min(n^2,n\sqrt{n\phi})`$, and if $`m`$ is bounded the baseline suffices. In the regime considered $`w`$ is small, so the labels are separated even after adding shifts.

Write $`X_i=3b+z_i`$ for a key in band $`b`$, where $`s_i\le z_i\le s_i+w`$. Fix **one band**. We need a positive constant probability for the following events for that band. They need not hold simultaneously over all bands.

1. In both this band and the next higher band if present, for either arm and every interval $`J`$ of residuals the number of keys in $`J`$ differs from $`m\,|J\cap[0,1]|/2`$ by at most $`0.01m`$. The bars here denote length.
2. In each of the two shift regions $`[0.35,0.40]`$ and $`[0.52,0.57]`$, divide from the left into complete consecutive blocks of width $`24/m`$, ignoring any remainder. In at least half the blocks of each region the first $`16/m`$ of the block contains a key from this band in **each** arm. In each such block mark one such key per arm, called a pair. The mark depends on the shift and label only. A region has $`\Theta(m)`$ marked pairs, with their residual intervals disjoint and ordered.

For the first assertion, use a grid of mesh $`0.001`$ on $`[0,1]`$. At each grid point $`v`$ the count with deterministic shift at most $`v`$ on a specified arm in a specified band has mean $`mv/2+O(1)`$ and variance at most $`m+1`$. Chebyshev's inequality and a union bound over this fixed grid give all errors at most $`0.001m`$ with probability tending to one as $`m`$ grows, uniformly in $`M`$. Monotonicity and $`|z_i-s_i|\le w`$ extend to all residual cutoffs, allowing at most $`0.003m`$ error on each cumulative count for sufficiently large $`m`$. Taking differences proves the asserted interval bound, including open endpoints by limits.

For each marked-pair candidate and either arm the first $`16/m`$ contains at least $`8M-1`$ grid positions. The probability the band is absent there is at most $`e^{-7}`$. By linearity and Markov's inequality, the probability that more than half the blocks of either region fail is at most $`8e^{-7}`$. Thus both properties hold with probability at least $`1/2`$ for all sufficiently large $`m`$. No independence between these two tests is required.

## Deterministic analysis on the event

At any point in the recursion a subproblem consists of a contiguous rank interval in its original order. Follow the unique subproblem containing all keys of this band with residual in $`[1/3,2/3]`$ until its first pivot among those keys. Such a pivot must occur, since there are linearly many of these keys and any other pivot leaves them all in one child.

* If this pivot has residual at least $`1/2`$, follow its lower child. Keep the pairs from $`[0.35,0.40]`$ and the keys of this band in $`[0.42,0.48]`$ as a set of anchors. This child has no higher-band exterior keys.
* Otherwise follow its upper child. Keep the pairs from $`[0.52,0.57]`$ and the keys of this band in $`[0.60,0.64]`$ as anchors. This child has no lower-band exterior keys, and every remaining key of the band has residual at least $`1/3`$.

In each case the anchors number at least $`0.02m`$ by property 1, and all selected pairs and anchors are present. We follow a single child at each step while at least one pair remains intact, always preserving the anchors. For a block starting at shift $`u`$, put $`v=u+17/m`$. Both marked keys have residual at most $`v`$. This is below the next block's beginning and below every anchor. Take the earliest intact pair in order of shift.

**Endpoint constraint.** If the first current position is in the band, it is on the left arm no later than the left marked key. Its shift is therefore at most $`u+16/m`$. The analogous assertion holds at the other end on the right arm. Thus each current endpoint in the band has residual at most $`v`$. This argument uses only monotonicity of the deterministic shifts, even if the noise completely changes the order inside a small block.

If there are no higher-band exterior keys, both endpoints have value at most $`3b+v`$. The median of the two endpoints and the middle item is at most that value. Follow the larger-key child. This destroys at most the earliest intact pair and preserves all anchors. This proves the required step for the entire first case and whenever the second case loses its higher exterior.

**Higher exterior still present in the second case.** The current keys in the band form a suffix in residual order. Suppose any surviving exterior key belongs to a band above $`b+1`$, or to $`b+1`$ with residual at least $`0.05`$. Then the interval contains all keys of $`b+1`$ with residual at most $`0.05`$, including a key on each arm by property 1. Their shifts are at most $`0.05`$, whereas the surviving keys in $`b`$ have shift at least $`1/3-w`$. Both endpoints must therefore be exterior. The pivot is exterior and its smaller-key child keeps the entire band portion.

In the remaining situation there are at most $`0.07m`$ exterior keys, all with shifts at most $`0.05`$. Let $`B`$ be the current number of keys in band $`b`$. Its counts on the two arms differ by at most $`0.02m`$ by property 1 applied to the suffix. Each arm has at least $`0.115m`$ keys of that band with residual in $`[0.75,1]`$, all still present because both a low pair and higher exterior survive. Their shifts exceed $`0.70`$. Therefore the number of current positions on **either** arm with shift at most $`0.70`$, even allowing all exterior positions on that arm, is bounded above by

```math
B/2+0.01m-0.115m+0.07m < B/2.
```

These small-shift positions form an initial segment on the left and a final segment on the right. Neither can contain a middle position. Thus the middle key has shift greater than $`0.70`$, lies in this band and exceeds every anchor. Each endpoint is either exterior or below the anchors by the endpoint constraint. Hence a pivot is either low, at most $`3b+v`$, or above all anchors. For a low pivot follow the larger child as before. For a high pivot follow the smaller child, preserving all pairs still intact and all anchors. If the pivot is in the band, there is then no higher exterior. Otherwise the same suffix argument remains available.

## Summing the charges

The followed path is finite. With anchors and an intact pair present it cannot terminate. Every step that destroys an intact pair uses a low pivot from the band and destroys at most one intact pair. That pivot compares with every anchor. Thus the band contributes $`\Omega(m^2)`$ comparisons **between its own keys** on the regularity event. Such comparisons are disjoint across bands. Taking expectations and summing over all $`M`$ bands gives $`\Omega(Mm^2)=\Omega(nm)`$, as claimed.

The specific third-position rule is essential to this proof. If an adversary may supply an arbitrary third key when keys from a higher band are mixed with those of the current band, the middle-position estimate need not hold. The weaker [exposed-sides bound](bands.md) remains available without this assumption.
