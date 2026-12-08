# The left tail has a common periodic correction on the double-log scale

**Later result.** [Paper 4, Theorem 3](../output/pdf/quicksort-shape.pdf#page=16) shows that the correction is nonconstant, has least period 2 log 2 − 1 and has oscillation greater than 9 × 10⁻⁹. This note records the earlier argument.

[Paper 1](../papers/left-tail/main.tex), Corollary 11, strengthens the one-sided upper bound below. That paper leaves constancy of the periodic correction open.

**Draft proof for review.** This sharpens the [bounded-error left-tail argument](limit-law.md#1-the-left-tail-at-bounded-logarithmic-error). The remaining question is whether the periodic function below is constant. No nontrivial oscillation is asserted.

## What the original formulas predict

Write $`X=-Z`$, $`K(t)=\log\mathbb E e^{tX}`$, $`L(x)=\Pr(X\ge x)=F(-x)`$ and

```math
a=2\log 2-1,\qquad b=\frac{a}{\log 2}=2-\frac1{\log 2},\qquad \Gamma=1/b.
```

In [Knessl and Szpankowski (1999), equation (63), p. 55](https://dmtcs.episciences.org/252/pdf#page=13), substitute $`w=-t`$. The prediction is

```math
e^{K(t)}\sim \frac{2\sqrt2}{\sqrt{\pi\log 2}}\sqrt t\,
\exp(b t\log t-\beta t).
```

Their $`\beta`$ is undetermined and unrelated to the right-tail notation in this repository. Write $`D=(b/e)\exp(\beta/b)`$ and $`B=2/(\pi\sqrt a)`$. The corresponding limiting-law predictions are

```math
L(x)\sim B\,e^{-D e^{x/b}},\qquad
f(-x)\sim B\,\frac D b e^{x/b} e^{-D e^{x/b}}.
```

The density is their [equation (86), p. 59](https://dmtcs.episciences.org/252/pdf#page=17) at $`y=-x`$. Its integral agrees with their [equation (17), pp. 46–47](https://dmtcs.episciences.org/252/pdf#page=4), which is stated for slowly growing finite-size deviations. Their transform ansatz in (59) already assumes a constant linear coefficient in $`K(t)`$.

## Proposed refinement

There exists a continuous $`a`$-periodic function $`P`$ such that, as $`x\to\infty`$,

```math
\log[-\log h(x)]=x/b+P(x)+o(1)
```

for $`h(x)=f(-x)`$ and, for every fixed integer $`k\ge0`$, for $`h(x)=\sup_{s\ge x}|L^{(k)}(s)|`$. In particular this includes $`L(x)`$ itself. The period $`a`$ is a period, with no claim of minimality. A construction of $`P`$ from the exact law follows.

### 1. The scaled transform

The bounded-error result gives $`e^{-C e^{x/b}}\le L(x)\le e^{-c e^{x/b}}`$ at large $`x`$, for some $`0<c<C`$. Hence

```math
K(t)=bt\log t+O(t).
```

For the lower bound use $`X\ge b\log t`$. For the upper bound decrease $`c`$ if necessary to cover $`x\ge0`$, and bound the MGF by $`1+t\int_0^\infty e^{tx-c e^{x/b}}dx\le1+bt\,c^{-bt}\Gamma_{\rm Euler}(bt)`$, then use Stirling's formula.

The exact transform recurrence from the fixed point is

```math
e^{K(t)}=\int_0^1\exp\{K(tu)+K(t(1-u))-t g(u)\}\,du.
```

Convexity bounds the sum of the first two terms below by $`2K(t/2)`$. Restricting to $`|u-1/2|\le t^{-1/2}`$ and using $`-g(u)\ge a-C(u-1/2)^2`$ gives

```math
K(t)\ge 2K(t/2)+at-\tfrac12\log t-O(1).
```

Set $`R(t)=K(t)/t-b\log t`$. For each $`t>0`$, the bounded sequence $`R(2^m t)`$ can decrease in step $`m`$ by at most $`O_t((1+m)2^{-m})`$ for all sufficiently large $`m`$. Its total negative variation is finite, so it converges. Denote the limit by $`r(t)`$, with $`r(2t)=r(t)`$. Consequently, for $`N=2^m`$,

```math
\Lambda_m(t)=\frac1N\log\mathbb E e^{Nt(X-ma)}
=\frac{K(Nt)}N-ma\,t\ \longrightarrow
\Lambda(t)=bt\log t+t r(t).
```

The functions on the left are convex and their limit is finite on $`(0,\infty)`$. Hence convergence is uniform on compact subintervals and $`\Lambda`$ is continuous and convex there. For instance, values at enclosing points bound all interior secant slopes on a smaller compact interval using convexity and a bound at one interior point. In particular $`r`$ is continuous, bounded, and multiplicatively periodic.

### 2. A second curvature inequality

The scaled fixed point gives

```math
\exp(N\Lambda_m(t))=
\int_0^1\exp\{N[\Lambda_m(tu)+\Lambda_m(t(1-u))-t g(u)]\}\,du.
```

Restrict to a fixed small neighborhood of any $`0<u<1`$, pass to the limit using compact convergence, and shrink the neighborhood. This yields

```math
\Lambda(t)\ge\Lambda(tu)+\Lambda(t(1-u))-t g(u).
```

Equality holds at $`u=1/2`$ because $`\Lambda(2s)=2\Lambda(s)+2as`$. Put $`Q(t)=\Lambda(t)-2t\log t`$. The inequality says $`Q(t)\ge Q(tu)+Q(t(1-u))-t`$. Comparing to equality at the midpoint yields

```math
2Q((v+w)/2)\ge Q(v)+Q(w)\quad(v,w>0).
```

Thus $`Q`$ is concave. The left and right derivatives of $`\Lambda`$ are ordered both ways by convexity of $`\Lambda`$ and concavity of $`Q`$, so $`\Lambda`$ is differentiable and

```math
0\le\Lambda'(t)-\Lambda'(s)\le2\log(t/s)\quad(0 < s < t).
```

In particular $`\Lambda'`$ is continuous. Since $`\Lambda'(2s)=\Lambda'(s)+a`$, its range is all of $`\mathbb R`$.

### 3. Returning to probabilities

Define $`I(y)=\sup_{t>0}(ty-\Lambda(t))`$. Each supremum is attained at an interior $`t`$ with $`\Lambda'(t)=y`$. The value is finite and positive since $`\Lambda(t)/t=b\log t+O(1)`$ at both ends. As a finite convex function on $`\mathbb R`$, $`I`$ is continuous. Each maximizing slope is strictly positive, so $`I`$ is strictly increasing. The scaling rule gives $`I(y+a)=2I(y)`$.

We claim that

```math
-\frac1N\log L(ma+y)\longrightarrow I(y).
\tag{1}
```

The lower bound on the negative log follows from the exponential Markov inequality. For the other direction, choose $`t`$ with $`\Lambda'(t)=y+\delta`$, $`\delta>0`$, and tilt by the density $`\exp\{Nt(X-ma)-N\Lambda_m(t)\}`$ relative to the original probability. Under this tilt $`X-ma`$ lies in $`(y,y+2\delta)`$ with probability tending to one. Indeed, exponential bounds using $`t\pm\epsilon>0`$ have strictly negative limiting exponents for small enough $`\epsilon>0`$ by differentiability. Undoing the tilt bounds the upper limit of the negative log divided by $`N`$ by $`I(y+\delta)+t\delta`$. Maximizers for $`y+\delta`$ stay bounded as $`\delta\downarrow0`$ by monotonicity and the range of $`\Lambda'`$. This proves (1).

Convergence in (1) is uniform for $`y`$ in compact intervals by monotonicity in $`y`$ and continuity of $`I`$, using a finite mesh. Set

```math
P(y)=\log I(y)-y/b.
```

Then $`P(y+a)=P(y)`$. Writing $`x=ma+y`$ with $`0\le y<a`$ proves the assertion for $`L`$.

### 4. Pointwise density and higher derivative suprema

For the upper bounds on magnitudes use the half-line Landau–Kolmogorov inequality as stated in [Fill and Hung (2018), Lemma 2.1](https://arxiv.org/pdf/1808.00643#page=4). For integers $`n>k\ge1`$,

```math
\sup_{s\ge x}|L^{(k)}(s)|\le C_{n,k} L(x)^{1-k/n}
\|L^{(n)}\|_\infty^{k/n}.
```

All derivative norms are finite. Apply (1), then let $`n\to\infty`$ after taking the limit inferior in $`m`$. This gives at least $`I(y)`$ for the lower limit of the scaled negative logs, also for $`f(-x)=|L'(x)|`$. Conversely, a forward difference of order $`k`$ and step one is dominated in absolute value by the corresponding derivative supremum. Its magnitude is $`(1+o(1))L(x)`$ by (1) and $`I(y+1)>I(y)`$. This proves matching bounds for the suprema.

For the pointwise density, use $`X\stackrel{d}{=}U X_1+(1-U)X_2-g(U)`$ with the two children and $`U`$ mutually independent. Require both children to lie in

```math
[x-a+\delta,\ x-a+2\delta].
```

For all sufficiently small fixed $`\delta>0`$, the map $`u\mapsto uX_1+(1-u)X_2-g(u)`$ lies above $`x+\delta/2`$ at $`1/2`$ and below $`x-\delta/2`$ at $`1/4`$, since $`g(1/4)>g(1/2)`$. On this interval its derivative is bounded in magnitude by a fixed constant $`C`$. Hence the preimage of $`[x-\epsilon,x+\epsilon]`$ has length at least $`2\epsilon/C`$ for $`0<\epsilon<\delta/2`$, by the intermediate value theorem and the Lipschitz bound. Averaging over the children and passing to the limit by continuity of the density gives

```math
f(-x)\ge C^{-1}\big[L(x-a+\delta)-L(x-a+2\delta)\big]^2.
```

At $`x=ma+y`$ the scaled negative log has upper limit at most $`2I(y-a+\delta)=I(y+\delta)`$ by strict increase and (1). Let $`\delta\downarrow0`$. All the bounds in this section are uniform on compact $`y`$ sets because (1) is uniform there and, for any fixed positive shift, the corresponding increase of $`I`$ has a positive minimum on a compact set. This completes the proposed refinement.

### 5. A quantitative one-sided bound

The [second audit](../audit/limit-law.md) gives a useful estimate in the direction that does not require a rate of compact convergence. For large $`t`$, apply the inequality from §1 at $`2^j t`$ and divide by $`2^j`$. Subtract the linear scaling term $`jat`$. Telescoping as $`j`$ goes from 1 to infinity yields

```math
K(t)\le \Lambda(t)+\sum_{j\ge1}2^{-j}\left(\tfrac12\log(2^jt)+C\right)
=\Lambda(t)+\tfrac12\log t+O(1).
```

The constant is uniform because the same split window works at every sufficiently large argument. At $`x=ma+y`$, $`0\le y<a`$, choose any maximizer $`s`$ for $`I(y)`$. All these choices stay in a single compact subinterval of $`(0,\infty)`$ by the derivative range and monotonicity. Then $`t=2^m s`$ maximizes the dual expression at $`x`$ and $`t`$ is comparable to $`I(x)=2^m I(y)`$. Exponential Markov thus gives

```math
L(x)\le C I(x)^{1/2}\exp(-I(x)).
```

For each fixed $`k\ge1`$ we also get

```math
\sup_{s\ge x}|L^{(k)}(s)|\le C_k I(x)^{2k+1/2}\exp(-I(x)).
```

Indeed [Zacharovas, Theorem 1](https://arxiv.org/pdf/1605.04018#page=2) gives exponential Fourier decay. Integration of $`|t|^{n-1}e^{-\eta |t|}`$ in Fourier inversion bounds $`\|L^{(n)}\|_\infty`$ by $`C^n(n-1)!`$. Take $`n=\lceil I(x)\rceil`$ in the interpolation inequality in §4. Its constant is $`O_k(n^k)`$ for $`n\ge2k`$ by [Fill–Hung, Lemma 2.1](https://arxiv.org/pdf/1808.00643#page=4). The derivative norm to the power $`k/n`$ costs another $`O_k(n^k)`$, and replacing the exponent 1 on the tail bound by $`1-k/n`$ costs only a bounded factor. These are upper bounds. They give neither the matching polynomial factors nor the exact leading constants.

## The unresolved step

A constant $`r(t)=-\beta`$ gives $`I(y)=(b/e)\exp((y+\beta)/b)`$ by optimization. Conversely a constant $`P`$ forces $`I`$ to be a pure exponential, and $`\Lambda(t)=\sup_y(ty-I(y))`$ by choosing $`y=\Lambda'(t)`$. This forces a constant $`r`$. Thus the existence of a single constant in the double-log tail is equivalent to constancy of the dyadic limit of $`K(t)/t-b\log t`$.

The two curvature conditions alone allow small nonconstant oscillations. For example, $`\Lambda(t)=bt\log t+\epsilon t\cos(2\pi\log_2 t)`$ has $`0<t\Lambda''(t)<2`$ for all sufficiently small nonzero $`\epsilon`$, and satisfies the dyadic scaling and limiting split inequality. It is only an example for the limiting equations. Nothing here proves it is selected by the exact transform. Even if constancy were established, the full multiplicative equivalents and the prefactors in the original paper would require a finer error estimate.

The [pointwise derivative note](left-derivatives.md) uses the compact limits above to obtain a positive locally Lipschitz derivative of the rate function and ratios between consecutive tail quantities. The common multiplicative factor is still undetermined.
