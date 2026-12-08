# A whole interval of beta splits without log-concavity

**Research note · 8 December 2026.** This computer-assisted argument awaits independent review. It strengthens the [single-parameter calculation and asymptotic result](beta-shape.md).

**Theorem.** For every real $`\alpha\ge35`$, the centered binary split-tree path-length limit with a $`\operatorname{Beta}(\alpha,\alpha)`$ split has a density that fails log-concavity. The bound 35 is sufficient. We do not identify a sharp transition or determine the number of modes.

Let $`U\sim\operatorname{Beta}(\alpha,\alpha)`$, $`H=-U\log U-(1-U)\log(1-U)`$ and $`\mu=\mathbb E H`$. Let $`X`$ be the centered finite-variance limit of [Broutin and Holmgren, Theorem 2.1](https://arxiv.org/pdf/1102.2541#page=6). Set
```math
 Z=4\alpha\mu X+2,\qquad m_j=\mathbb E[Z^j]/j!.
```
The [moment obstruction](beta-shape.md#a-moment-obstruction) gives $`m_5m_7\le m_6^2`$ for a log-concave density when the two odd moments are positive. We certify over the entire parameter range that
```math
 m_5,m_6,m_7>0,\qquad m_5m_7>\frac{5001}{5000}\,m_6^2.
```
Since the affine transformation preserves log-concavity, this proves the result.

## A compact parameter and a positive series

Put $`w=1/(2\alpha)`$, $`R=(2U-1)^2`$, $`T=R/w`$ and $`G=4\alpha(\log 2-H)`$. The parameter range maps to $`0<w\le 1/70`$. The beta integral for $`R\sim\operatorname{Beta}(1/2,\alpha)`$ and the entropy expansion give
```math
 q_0=1,\qquad q_{j+1}=q_j\frac{2j+1}{1+(2j+1)w},
 \quad q_j=\mathbb E T^j,\qquad
 G=T S(R),\qquad S(z)=\sum_{k\ge0}\frac{z^k}{(k+1)(2k+1)}.
```
In particular the moment recursion is regular all the way to $`w=0`$. Write $`s_{\ell k}=[z^k]S(z)^\ell`$ and $`N=26`$. All coefficients are nonnegative and $`S(1)=2\log 2`$. Truncating $`S`$ before degree $`N`$ suffices for every $`s_{\ell k}`$ with $`k<N`$. Define $`b_\ell=(2\log 2)^\ell-\sum_{k<N}s_{\ell k}`$. For $`\ell+2d\le7`$ we enclose
```math
 \begin{aligned}
 r_{\ell d}&=\mathbb E[G^\ell R^d]
 =w^d\sum_{k<N}s_{\ell k}q_{\ell+d+k}w^k+E_{\ell d},\\
 0&\le E_{\ell d}\le b_\ell w^{d+N}q_{\ell+d+N}.
 \end{aligned}
```
Indeed $`R^k\le R^N`$ for every omitted term. This bound uses the exact beta moments.

## Moment certificate

The fixed point becomes $`Z\stackrel d=UZ_1+(1-U)Z_2+G-\mathbb E G`$ since the weights sum to one. Put
```math
 g_{\ell d}=\sum_{i=0}^{\ell}
 \frac{(-r_{10})^{\ell-i}r_{id}}{(\ell-i)!\,i!}
 =\frac{\mathbb E[(G-\mathbb E G)^\ell R^d]}{\ell!}.
```
Conditional on $`R`$, the sign of $`2U-1`$ is uniform. Therefore
```math
 B_{ij\ell}=\frac{\mathbb E[U^i(1-U)^j(G-\mathbb E G)^\ell]}{\ell!}
 =2^{-i-j}\sum_{d=0}^{\lfloor(i+j)/2\rfloor}
 \left([z^{2d}](1+z)^i(1-z)^j\right)g_{\ell d}.
```
Expand the fixed point through order seven, starting with $`m_0=1,\ m_1=2`$. Independence gives
```math
 m_n=\frac{\displaystyle\sum_{\substack{i+j+\ell=n\\i,j<n}}
      m_i m_j B_{ij\ell}}
 {1-2B_{n,0,0}},\qquad 2\le n\le7.
```
The denominator is strictly positive because $`0<U<1`$ almost surely. The program pairs the equal terms with $`i,j`$ interchanged.

The [verifier](../scripts/check_beta_range.py) uses Arb balls at 120-bit precision. It starts with the closed interval $`[0,1]`$ for $`70w`$, evaluating all formulas by outward enclosure. If a denominator or final strict inequality is undecided it bisects the interval. Every accepted interval certifies all of its parameters simultaneously, and failure to decide by the depth limit aborts the run. The endpoint zero simply closes the interval for the recursion.

With Python and `python-flint==0.9.0` installed, run from the repository root.

```sh
python3 scripts/check_beta_range.py
```

The [recorded run](../results/beta-range.txt) covered the full parameter interval in 2,858 closed subintervals. No assumption of monotonicity in $`\alpha`$ is used.
