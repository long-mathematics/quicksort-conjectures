# Audit of the limit law and the left tail

**8 December 2026** · [Baseline c262c06](https://github.com/long-mathematics/quicksort-conjectures/tree/c262c06) · [Limit law](../notes/limit-law.md) · [Phase refinement](../notes/left-refinement.md)

**Later results.** See the [pointwise derivative argument](../notes/left-derivatives.md) and [sign-change bounds](../notes/sign-changes.md). The latter use the cumulant calculation below for the finite certificate. The proof of diverging excess uses published tail control directly.

**Verdict.** The bounded-error argument, the periodic refinement, the negative cumulant and the derivative sign-change implication survived this internal review. The new square tests below exclude every nontrivial integer convolution root, including a square root. This stronger statement needs independent review. The numerical evidence for unimodality and log-concavity remains inconclusive.

## Left-tail stress tests

1. **Does the density recursion lose too much width?** For the notation of the limit-law note, take $`d=1/6`$. On $`[1/3,2/3]`$ one has $`g''(u)=2/(u(1-u))\le9`$. Thus $`g(u)+a\le\delta/8`$ throughout the retained split interval. The second child differs from $`s`$ by at most $`\delta/4`$, leaving slack at both ends even at $`t=1`$. The Jacobian of $`(u,z-s)`$ is one, and the density factor $`1/(1-u)`$ only enlarges the lower bound. The geometric tolerances have finite total loss and a finite weighted logarithmic cost. Replacing them by one fixed tolerance would change the leading exponent.
2. **Could signs cancel in the derivative argument?** All the shifted tail values together are negligible relative to the unshifted value for the chosen step. The finite difference controls a supremum only. This is the distinction in [Fill–Hung (1.19)–(1.20)](https://arxiv.org/pdf/1903.07775#page=5). No pointwise lower bound for a higher derivative follows.
3. **Is a two-sided transform estimate being assumed?** The downward variation of the bounded normalized transform is summable along each dyadic sequence. This suffices for existence of the limit. Convexity of the scaled log transforms supplies compact uniform convergence away from zero. The split inequality uses a lower bound on the integral over an interior interval. It needs no limiting interchange near the endpoints. The [new one-sided estimate](../notes/left-refinement.md#5-a-quantitative-one-sided-bound) keeps the factor lost by the width of that interval.
4. **Could a corner in the limiting transform obstruct tilting?** Subtracting $`2t\log t`$ gives a concave function because the midpoint is an exact maximizer. The jump in the derivative is therefore both nonnegative and nonpositive. A flat segment in $`\Lambda'`$ is harmless. If $`\Lambda'(t)=y+\delta`$, the upper and lower escape exponents under the tilt are $`\Lambda(t+\eta)-\Lambda(t)-\eta(y+2\delta)`$ and $`\Lambda(t-\eta)-\Lambda(t)+\eta y`$. Both equal $`-\eta\delta+o(\eta)`$ as $`\eta\downarrow0`$. Neither uniqueness of the optimizer nor strict convexity is needed.
5. **Could the pointwise density be much smaller than a tail difference?** For fixed child values in the stated window, the derivative of the split map on $`[1/4,1/2]`$ has magnitude at most $`\delta+2\log3`$. Choosing $`5\delta/2 < g(1/4)-g(1/2)`$ gives both endpoint margins. Since the image of the preimage contains the full target interval, the Lipschitz bound gives the required lower bound on its length even if the split map turns around. The compact uniform limit is taken at fixed $`\delta`$ before sending $`\delta`$ to zero.
6. **Does the periodic result settle the prefactor?** No. A nonconstant oscillatory example in the note satisfies the limiting inequalities. It does not solve the original recurrence. Conversely even a constant phase only determines the leading negative logarithm. The prefactors in [Knessl–Szpankowski (63) and (86)](https://dmtcs.episciences.org/252/pdf#page=13) require finer information.

## A stronger obstruction to convolution roots

**Proposed theorem.** For no integer $`m\ge2`$ does a real random variable $`Y_m`$ exist such that $`m`$ independent copies sum in law to $`Z`$. This says nothing about convolution factors with different laws.

[Fill's question](https://archive.birs.ca/files/2016/16w5048/files/Fill.pdf#page=46) concerns infinite divisibility. A single negative even cumulant rules out divisibility of all orders together, but leaves individual small orders undecided. Test a necessary positivity condition for each order instead. The [certificate](../scripts/check_roots.py) and [saved output](../results/roots.txt) use only integers and rationals. The trial polynomials were found numerically by looking for a negative direction in a moment matrix. The verifier uses their integer coefficients directly.

### A separate recurrence for the cumulants

Use the functions $`P_n,B,K`$ of [the first certificate](../notes/limit-law.md#2-infinite-divisibility). Write $`a_h=[t^h]P_h(t)B(t)`$. Then

```math
[t^n] e^{-t}P_{n+1}(t) B(t)=\sum_{h=0}^n a_h a_{n-h}.
```

To see this, multiply the transform recurrence by $`P_{n+1}(t)`$ before extracting the coefficient. On the right put $`v=ut`$, $`w=(1-u)t`$ and replace the multiplier by $`P_{n+1}(v+w)`$. The monomial $`v^h w^{n-h}`$ acquires weight $`u^h(1-u)^{n-h}`$. Before coefficient extraction the integral of this weight against $`K(v,w;u)`$ is

```math
\frac{P_h(v)P_{n-h}(w)}{P_{n+1}(v+w)}.
```

The denominator cancels. The two factors separate, proving the identity. The domination used in the original beta-integral proof is unaffected by a fixed polynomial multiplier. In degree $`n\ge2`$ the unknown $`b_n`$ has coefficients $`(n+1)!`$ and $`2n!`$ on the two sides. Their difference $`(n-1)n!`$ is positive. The initial coefficients are $`b_0=1,b_1=0`$, giving $`a_0=1,a_1=2`$.

This calculation removes the original reciprocal-polynomial expansion. A [separate comparison](../REPRODUCE.md#optional-comparison-of-cumulant-recurrences) gave exact agreement with the original recursion at every order through 40. The two calculations share the beta integral, so this comparison checks the algebra downstream of that step. The verifier computes $`c_j=j![t^j]\log B(t)`$ up to 40 and checks the earlier rational value at 12. For $`j\ge2`$ use $`\kappa_j=c_j-(-2)^j(j-1)!\zeta(j)`$, consistent with the [Hennequin formula in Hoffman–Kuba, Theorem 6](https://arxiv.org/pdf/1906.08347#page=28).

### Rigorous rounding

For $`k\ge2`$ write $`\eta(k)=(1-2^{1-k})\zeta(k)`$. If $`U`$ is the product of $`k`$ independent uniforms on $`(0,1)`$, then $`\mathbb E U^{j-1}=j^{-k}`$ and $`\eta(k)=\mathbb E[1/(1+U)]`$ by the alternating series. Expand $`1/(1+U)`$ in $`(1-U)/2`$ through $`M`$ terms. The remainder is $`2^{-M}(1-U)^M/(1+U)`$, between zero and $`2^{-M}`$. By the binomial theorem the partial sum after expectation, multiplied by $`2^M`$, is

```math
\sum_{j=1}^M (-1)^{j-1} j^{-k}\sum_{s=j}^M \binom{M}{s}.
```

Indeed, the finite geometric sum times $`2^M`$ is $`(2^M-(1-U)^M)/(1+U)`$, and multiplying the claimed polynomial by $`1+U`$ verifies the coefficients. The program floors each signed summand and adds $`M+1`$ at the upper endpoint to cover all truncations. It uses $`M=420`$ and outward rounding to enclose $`S\kappa_k`$ by integers, where $`S=2^{288}`$. Both possible signs of the zeta multiplier are handled.

### Square tests and coverage of all orders

If the root existed, its MGF would be finite at every real argument since its $`m`$-th power is $`\psi`$. In a neighborhood of zero its log would equal $`(\log\psi)/m`$. Thus its moments must satisfy

```math
\mu_0=1,\qquad \mu_n=\frac1m\sum_{j=2}^n \binom{n-1}{j-1}\kappa_j\mu_{n-j}\qquad(n\ge1).
```

This follows by differentiating the exponential series and using $`\kappa_1=0`$. The degree in $`1/m`$ is at most $`\lfloor n/2\rfloor`$. The verifier propagates integer intervals for $`S^\ell`$ times the coefficient of $`m^{-\ell}`$, taking all four endpoint products in each multiplication. For a real polynomial $`p(x)=\sum_i p_i x^i`$ of degree $`d`$ it is necessary that

```math
Q_p(m)=\sum_{i,j=0}^d p_i p_j \mu_{i+j}=\mathbb E[p(Y_m)^2]\ge0.
```

The integer lists in the program are in ascending degree order. For $`m=2,3,5,7`$, the respective degrees are $`20,14,10,9`$. In every case the certified upper endpoint is negative. Grouping four or six summands into two equal groups would give a square root, so those orders are excluded as well.

For $`m\ge8`$ use the single polynomial

```math
p(x)=x-17x^2-25x^3+180x^4-224x^5+107x^6-20x^7+x^8.
```

Expand $`m^8 Q_p(m)`$ in powers of $`m-8`$. The degree-eight coefficient vanishes because $`p(0)=0`$. The remaining coefficients, from degree zero through seven, have integer upper bounds

```math
(-18572309,-111437587,-60832420,-13910109,-1630255,-99359,-2744,-18).
```

Every coefficient is negative, which proves the required contradiction over the whole remaining range. The use of $`m-8`$ here is just polynomial algebra. No assumption about the existence of noninteger convolution powers enters the argument.

## Shape questions

The [definition and Corollary 1.4 of Kwaśnicki–Simon](https://arxiv.org/pdf/1910.07752#page=3) apply to a smooth probability density vanishing at both ends with the minimal count of sign changes at every order. The paper uses the older phrase “probability distribution function” in that corollary, but its definition and proof concern the density or measure. A CDF would fail the vanishing condition. The negative twelfth cumulant alone suffices for this application. The moment obstruction does not identify the first exceptional derivative.

The diagnostic uses the even real part in Fourier inversion and the multipliers $`-it`$ and $`(-it)^2`$ for the stated convention. Centering the quadrature toll and normalizing its weights change the discrete approximation slightly. The sampled curvatures and one sampled sign change remain evidence on a finite grid. In particular the positive posterior score variance in a mixture prevents inferring log-concavity merely from the components.
