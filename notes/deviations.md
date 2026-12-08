# From optimal coupling to relative errors at polynomial tail probabilities

**Draft corollary.** This note separates a consequence of published bounds from a strengthening conditional on the [rates argument](rates.md). It concerns ordinary Quicksort on distinct keys.

For either sign let $`V=\pm Z`$, $`V_n=\pm Y_n`$, $`T(x)=\Pr(V>x)`$, and $`h=-T'`$ in the notation of the rates note. Fix $`A>0`$ and $`0<\epsilon<1/2`$. Uniformly for $`x\ge0`$ such that $`T(x)\ge n^{-A}`$ we propose

```math
\left|\frac{\Pr(V_n>x)}{T(x)}-1\right|=O_{A,\epsilon}(n^{-1+\epsilon}).
\tag{1}
```

At lattice points $`x`$ of $`V_n`$, the corresponding local statement is

```math
|n\Pr(V_n=x)-h(x)|=O_{A,\epsilon}(n^{-1+\epsilon}T(x)).
\tag{2}
```

The same reasoning gives (1) with exponent $`-1/2+\epsilon`$ using just the published $`W_p`$ bounds for all fixed $`p`$ of [Fill and Janson](https://arxiv.org/pdf/math/0105248). Thus even the qualitative relative **tail** estimate does not require the new transport argument. Compare [Fill and Hung, Theorems 3.3–3.4](https://arxiv.org/pdf/1903.07775#page=12). For example, the polynomial range includes $`0\le x\le B\log n/\log\log n`$ on the right for every fixed $`B`$, by [Janson's lower bound](https://arxiv.org/pdf/1508.07230). On the left it includes $`0\le x\le b\log\log n+C`$ for each fixed $`C`$ by the proposed [bounded-error estimate](limit-law.md), where $`b=2-1/\log 2`$. In each example choose $`A`$ sufficiently large depending on the range.

## Proof

Suppose $`W_p(V_n,V)\le C_p n^{-\rho}\log n`$ for every fixed finite $`p`$, with $`\rho=1`$ or $`1/2`$. A useful fact about a smooth tail with all derivatives bounded is that for every integer $`r\ge2`$,

```math
h(y)\le C_r T(y)^{1-1/r}.
```

This is the half-line interpolation inequality in [Fill and Hung, Lemma 2.1](https://arxiv.org/pdf/1808.00643#page=4) applied to $`T`$ on $`[y,\infty)`$. In particular $`T^{1/r}`$ is globally Lipschitz, so for any $`d>0`$, $`|v|\le n^{-d}`$ and $`r>A/d`$,

```math
T(x+v)/T(x)=1+O_r(|v|n^{A/r}).
```

Take $`v=n^{-\rho+\epsilon/3}`$ and $`r`$ with $`A/r<\epsilon/3`$. Under an optimal coupling the chance of a discrepancy above $`v`$ is at most $`C_p(n^{-\epsilon/3}\log n)^p`$, which is $`O(n^{-A-1})`$ by choosing $`p`$ sufficiently large. Sandwich between the two limit tails at $`x\pm v`$ and add this error. This proves (1) with exponent $`-\rho+\epsilon`$, including the version with a weak inequality.

Here are details giving (2) without losing a fixed power by taking a first difference. By the fundamental-interval bound in [part 3](rates.md), Fourier inversion over $`[-\pi n,\pi n]`$ gives a smooth function $`h_n`$ agreeing with $`n\Pr(V_n=x)`$ at the lattice points. All its derivatives of fixed order are bounded uniformly in $`n`$ by integration of the weighted characteristic function. Rescaling from $`N`$ to $`n`$ preserves these bounds, since the frequency multiplier is $`N/n`$.

Put $`d=\epsilon/4`$, $`m=\lfloor n^{1-d}\rfloor`$, $`a_n=m/n`$ and choose a fixed integer $`R`$ with $`dR>A+1`$. For $`j=1,\ldots,R`$ take the averages over the $`jm`$ lattice points strictly after $`x`$ up to $`x+ja_n`$. For $`h_n`$ these equal the differences of the two finite tails divided by $`ja_n`$. For $`h`$ they differ from the corresponding limit tail differences divided by $`ja_n`$ by at most $`n^{-1}\sup_{y\ge x}|h'(y)|`$, using right-endpoint quadrature. Applying the same interpolation inequality at order two with a large enough denominator order bounds this last supremum by $`O(n^{\epsilon/4}T(x))`$. By (1) with $`\epsilon/4`$ in place of $`\epsilon`$ and $`A+1`$ in place of $`A`$, all these averages of $`h_n-h`$ are $`O(n^{-\rho+\epsilon/2}T(x))`$. The enlarged range is valid because $`T(x+ja_n)/T(x)\to1`$ uniformly by the Lipschitz estimate.

A bounded linear combination of the averages reproduces the value at $`x`$ of every polynomial of degree below $`R`$. Indeed the matrix of averages of $`((y-x)/a_n)^l`$, $`0\le l<R`$, tends entrywise to $`j^l/(l+1)`$, an invertible scaled Vandermonde matrix. Use the exact finite matrix for large $`n`$. Taylor's theorem now costs $`O_R(a_n^R)=O(n^{-A-1})`$ in passing from the averages to the point value. This proves (2) with exponent $`-\rho+\epsilon`$.

## Scope

For the right side the [proposed equivalent](right-tail.md) gives $`h(x)/T(x)\sim w(x)`$. On the left the [proposed common phase](left-refinement.md) implies $`\log h(x)/\log T(x)\to1`$. Thus for either sign and fixed $`A`$, $`T(x)/h(x)\le n^{o(1)}`$ on the stated range, using positivity on compact sets. Subject to these extra results, (2) gives a relative local error $`O(n^{-1+\epsilon})`$ after decreasing the input $`\epsilon`$. This does not extend to the entire support. At the most unbalanced and most balanced trees the finite distribution has different constraints.
