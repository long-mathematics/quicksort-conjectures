# From optimal coupling to relative errors at polynomial tail probabilities

**Draft corollary.** This note separates a consequence of published bounds from a strengthening conditional on the [rates argument](rates.md). It concerns ordinary Quicksort on distinct keys. The [second audit](../audit/variants.md) checks both signs, lattice endpoints and the source hypotheses.

For either sign let $`V=\pm Z`$, $`V_n=\pm Y_n`$, $`T(x)=\Pr(V>x)`$, and $`h=-T'`$ in the notation of the rates note. Fix $`A>0`$ and $`0 < \epsilon < 1/2`$. Uniformly for $`x\ge0`$ such that $`T(x)\ge n^{-A}`$ we propose

```math
\left|\frac{\Pr(V_n>x)}{T(x)}-1\right|=O_{A,\epsilon}(n^{-1+\epsilon}).
\tag{1}
```

At lattice points $`x`$ of $`V_n`$, the corresponding local statement is

```math
|n\Pr(V_n=x)-h(x)|=O_{A,\epsilon}(n^{-1+\epsilon}T(x)).
\tag{2}
```

Both estimates also hold with exponent $`-1/2+\epsilon`$ by using the published $`W_p`$ bounds for all fixed $`p`$ of [Fill and Janson, Theorem 3.1](https://arxiv.org/pdf/math/0105248#page=12) and, for (2), the elementary Fourier decay argument recalled below. In either version we can replace $`T(x)`$ on the right side of (2) by $`h(x)`$, giving a relative error for individual masses. This last step uses a crossing argument with no dependence on the conjectured tail equivalents.

Compare [Fill and Hung, Theorems 3.3–3.4](https://arxiv.org/pdf/1903.07775#page=12). For example, the polynomial range includes $`0\le x\le B\log n/\log\log n`$ on the right for every fixed $`B`$, by [Janson's lower bound](https://arxiv.org/pdf/1508.07230). On the left it includes $`0\le x\le b\log\log n+C`$ for each fixed $`C`$ by the proposed [bounded-error estimate](limit-law.md), where $`b=2-1/\log 2`$. In each example choose $`A`$ sufficiently large depending on the range.

## Proof

Suppose $`W_p(V_n,V)\le C_p n^{-\rho}\log n`$ for every fixed finite $`p`$, with $`\rho=1`$ or $`1/2`$. A useful fact about a smooth tail with all derivatives bounded is that for every integer $`r\ge2`$,

```math
h(y)\le C_r T(y)^{1-1/r}.
```

This is the half-line interpolation inequality in [Fill and Hung, Lemma 2.1](https://arxiv.org/pdf/1808.00643#page=4) applied to $`T`$ on $`[y,\infty)`$. In particular $`T^{1/r}`$ is globally Lipschitz, so for any $`d>0`$, $`|v|\le n^{-d}`$ and $`r>A/d`$,

```math
T(x+v)/T(x)=1+O_r(|v|n^{A/r}).
```

Take $`v=n^{-\rho+\epsilon/3}`$ and $`r`$ with $`A/r < \epsilon/3`$. Under an optimal coupling the chance of a discrepancy above $`v`$ is at most $`C_p(n^{-\epsilon/3}\log n)^p`$, which is $`O(n^{-A-1})`$ by choosing $`p`$ sufficiently large. Sandwich between the two limit tails at $`x\pm v`$ and add this error. This proves (1) with exponent $`-\rho+\epsilon`$, including the version with a weak inequality.

## Lattice probabilities

Here are details giving (2) without losing a fixed power by taking a first difference. By the fundamental-interval bound in [part 3](rates.md), Fourier inversion over $`[-\pi n,\pi n]`$ gives a smooth function $`h_n`$ agreeing with $`n\Pr(V_n=x)`$ at the lattice points. All its derivatives of fixed order are bounded uniformly in $`n`$ by integration of the weighted characteristic function. Rescaling from $`N`$ to $`n`$ preserves these bounds, since the frequency multiplier is $`N/n`$. Specifically, write $`\phi_{V_n}`$ for the characteristic function. Then

```math
h_n(y)=\frac{1}{2\pi}\int_{-\pi n}^{\pi n}e^{-ity}\phi_{V_n}(t)\,dt.
```

The ordinary characteristic-function bound alone is used here. On a fixed band $`4\pi\le |t|\le8\pi`$ intersected with the fundamental interval for $`M_N`$, weak convergence and span one for $`N\ge4`$ give a uniform modulus bound below one. Larger frequencies inherit it through the larger child. The smaller child yields uniform decay, then decay of every polynomial order, by the two maximum arguments of §3 of the rates note. These steps for $`\phi_N`$ do not require an estimate on the normalized difference $`B_N`$. The sign of $`V_n`$ simply reflects frequencies. The interpolation $`h_n`$ need not be nonnegative between lattice points.

Put $`d=\epsilon/4`$, $`m=\lfloor n^{1-d}\rfloor`$, $`a_n=m/n`$ and choose a fixed integer $`R`$ with $`dR>A+1`$. For $`j=1,\ldots,R`$ take the averages over the $`jm`$ lattice points strictly after $`x`$ up to $`x+ja_n`$. For $`h_n`$ these equal the differences of the two finite tails divided by $`ja_n`$. For $`h`$ they differ from the corresponding limit tail differences divided by $`ja_n`$ by at most $`n^{-1}\sup_{y\ge x}|h'(y)|`$, using right-endpoint quadrature. Applying Lemma 2.1 at derivative order two to $`T`$, with integer denominator order $`r>\max(2,8A/\epsilon)`$, bounds this last supremum by $`C_r T(x)^{1-2/r}`$, hence by $`O(n^{\epsilon/4}T(x))`$. By (1) with $`\epsilon/4`$ in place of $`\epsilon`$ and $`A+1`$ in place of $`A`$, all these averages of $`h_n-h`$ are $`O(n^{-\rho+\epsilon/2}T(x))`$. The enlarged range is valid because $`T(x+ja_n)/T(x)\to1`$ uniformly by the Lipschitz estimate.

A bounded linear combination of these averages reproduces the value at $`x`$ of any polynomial $`P`$ of degree below $`R`$. To see the exact weights, let $`S(z)`$ be the polynomial of degree at most $`R`$ with $`S(0)=0`$ and

```math
S(z)-S(z-1)=P(x+z/n).
```

Such a polynomial exists because taking a backward difference lowers each positive degree by one with nonzero leading coefficient. The average polynomial $`Q(z)=S(z)/z`$ has degree below $`R`$. Its values at $`jm`$ are the required right-endpoint averages, and $`Q(-1)=-S(-1)=P(x)`$. Interpolating at $`-1`$ gives weights

```math
c_j=(-1)^{j-1}\binom{R}{j}\prod_{1\le l\le R,\ l\ne j}\left(1+\frac{1}{lm}\right),
\qquad |c_j|\le (R+1)\binom{R}{j}.
```

The shift by one is essential. Interpolating at zero would give the wrong value even for a linear polynomial. Applying the identity to the degree-$`(R-1)`$ Taylor polynomial of $`h_n-h`$ at $`x`$ costs $`O_R(a_n^R)=O(n^{-A-1})`$ by the uniform derivative bounds. This proves (2) with exponent $`-\rho+\epsilon`$.

## A lower bound on density relative to the tail

For either sign we claim, with an absolute constant $`c>0`$,

```math
h(x)\ge \frac{c\,T(x)}{1+|\ln T(x)|}\qquad (x\ge 0). \tag{3}
```

Write $`V=\xi Z`$ with $`\xi\in\{-1,1\}`$. By the fixed point identity, conditional on independent copies $`V_1,V_2`$, a fresh uniform $`U`$ gives a sample via

```math
q(U)=UV_1+(1-U)V_2+\xi g(U),
\qquad g(u)=1+2u\ln u+2(1-u)\ln(1-u).
```

Extend continuously to the endpoints. Write $`p=T(x)`$ and first let $`x`$ be large. The probability both endpoints of $`q`$ exceed $`x-1`$ is $`T(x-1-\xi)^2`$. For $`\xi=-1`$ this equals $`p^2`$. For $`\xi=1`$ it is $`o(p)`$ by [Janson, Theorem 1.1(ii)](https://arxiv.org/pdf/1508.07230#page=2), which gives $`\ln T(x)\sim-x\ln x`$ on the right. Thus this exceptional probability is at most $`p/8`$ eventually.

Let $`\delta=p/16`$, $`M=\ln(16\mathbb E e^{|Z|}/p)`$. The [finite exponential moments](https://arxiv.org/pdf/math/0005235#page=3) make $`M=O(1+|\ln p|)`$. The probability of either $`|V_i|>M`$ is at most $`p/8`$, and the probability of $`U`$ outside $`[\delta,1-\delta]`$ is $`p/8`$. Call the pair good if both magnitudes are at most $`M`$ and some endpoint is at most $`x-1`$. On every good pair the corresponding endpoint of the trimmed interval has value below $`x`$, since the change is at most

```math
2M\delta+2\big[-\delta\ln\delta-(1-\delta)\ln(1-\delta)\big]=o(1).
```

On the trimmed interval $`|q'|\le L=2M+2\ln(1/\delta)`$. For each $`\eta>0`$ the probability over pairs of being good and having some trimmed value above $`x+\eta`$ is at least $`T(x+\eta)-3p/8`$, by considering the random choice of $`U`$. For every such pair the part of the interval mapped into $`(x,x+\eta)`$ has length at least $`\eta/L`$. Indeed, on a path between the low and high points, take the first crossing of the upper level and the last crossing of the lower level before it. This uses no monotonicity assumption on the whole path. Integrating against the independent uniform $`U`$ gives

```math
\Pr(x < V < x+\eta)\ge (\eta/L)\big(T(x+\eta)-3p/8\big).
```

Divide by $`\eta`$ and send it to zero at fixed $`x`$. Continuity gives $`h(x)\ge 5p/(8L)`$ for all sufficiently large $`x`$. Strict positivity and continuity on the remaining compact interval complete (3).

Consequently $`T(x)/h(x)=O_A(1+\ln n)`$ throughout the polynomial range. Use (2) with $`\epsilon/2`$ to absorb that logarithm, obtaining

```math
\left|\frac{n\Pr(V_n=x)}{h(x)}-1\right|=O_{A,\epsilon}(n^{-\rho+\epsilon})
```

at lattice points. This is a statement about every fixed polynomial probability level. It gives no uniform estimate over the entire support or at superpolynomially rare levels.

The [martingale argument](rare-tails.md) extends the tail comparison beyond the polynomial range. A relative local limit theorem there is still missing.
