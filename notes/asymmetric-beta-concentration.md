# Where concentrated asymmetric beta splits lose log-concavity

Use $`N=a+b`$, $`p=a/N`$, $`\eta=(a-b)/\sqrt N`$, $`H(u)=-u\log u-(1-u)\log(1-u)`$ and $`\mu=\mathbb E H(U)`$ for $`U\sim{\rm Beta}(a,b)`$. Write $`Y=\mu X`$ for the centered entropy fixed point of the [binary split-tree model](asymmetric-beta.md). The results below concern the limit law for each pair of parameters. Concentrating the split distribution is a second limit, taken in the parameters.

**An explicit failure region.** For every real pair satisfying
```math
 a+b\ge4096,\qquad |a-b|\le\tfrac12\sqrt{a+b},
```
the density fails log-concavity. The [finite parameter verifier](../scripts/check_asymmetric_beta_band.py) uses moments through order seven.

**A spatial witness with a wider parameter range.** For all sufficiently large $`N`$, uniformly for $`(a-b)^2\le0.47N`$, the log density of $`2N\mu X`$ has **positive second derivative at $`23/2`$**. In the original $`X`$ coordinate that point is $`23/(4N\mu)`$. This second result gives no explicit minimum $`N`$. It follows from tilted inversion in a family of limiting distributions. The [two-tail theorem](asymmetric-beta.md) implies that every such finite-parameter law has a zero of log curvature on each side of its positive-curvature point.

**Farther from the diagonal.** Suppose $`N\to\infty`$, $`p`$ stays in a compact subset of $`(0,1)`$, and $`|\eta|\to\infty`$. Then
```math
 \frac{\sqrt{2N}\,\mu X}{|\log((1-p)/p)|}
 \ \Longrightarrow\ {\cal N}(0,1).
```
The variances converge to one, and the densities and all their fixed spatial derivatives converge uniformly on $`\mathbb R`$. In particular, on every fixed compact interval in these standardized units the log curvature converges uniformly to $`-1`$. Any positive-curvature witnesses along such a sequence must eventually leave every fixed compact interval.

## Finite-parameter moment proof

Let $`D=\sqrt N(2U-1)`$, $`w=1/N`$, $`M_k=\mathbb E D^k`$. By exchanging the children take $`\eta\ge0`$. The beta density satisfies $`\mathbb E[(U-p)g(U)]=\mathbb E[U(1-U)g'(U)]/N`$, by integration by parts. Using $`g(u)=(\sqrt N(2u-1))^k`$ yields the positive recurrence
```math
 M_0=1,\quad M_1=\eta,\quad
 (1+kw)M_{k+1}=\eta M_k+kM_{k-1}.
```
Put $`R=D^2/N`$, $`G=2N(\log2-H)=D^2 S(R)`$ where $`S(z)=\sum_{k\ge0}z^k/((k+1)(2k+1))`$. The recursion for $`2NY+2`$ has centered toll $`G-\mathbb E G`$ and first moment 2. Its two children have the same distribution. Thus the polynomial in $`2U-1`$ multiplying any function of $`R`$ in this recursion can be replaced by its even part **after adding the interchanged $`(i,j)`$ and $`(j,i)`$ terms**. At $`i=j`$ it is already even. The same argument applies to the denominator $`1-\mathbb E(U^n+(1-U)^n)`$.

Consequently the [symmetric entropy-series enclosure](beta-range.md#moment-certificate) applies with $`q_j=M_{2j}`$. All of its omitted-series bounds use only the nonnegative entropy-series coefficients and $`0\le R\le1`$. The verifier covers $`0\le w\le1/4096`$ in 64 closed strips and subdivides $`0\le\eta\le1/2`$ adaptively. With $`m_j=\mathbb E(2NY+2)^j/j!`$, all boxes give $`m_5,m_6,m_7>0`$ and $`m_5m_7>1.0001\,m_6^2`$. The [half-line moment inequality](beta-shape.md#a-moment-obstruction) for log-concave densities proves failure. See the [recorded output](../results/asymmetric-beta-band.txt).

## A noncentral chi-square family at the intermediate scale

Consider any sequence with $`N\to\infty`$, $`\eta\to h\in\mathbb R`$. The moment recurrence above gives $`D\Rightarrow Z+h`$ with convergence of every moment, where $`Z`$ is standard normal. The same recurrence with $`w=0`$ is Gaussian integration by parts. The normal is moment-determinate. The entropy series gives $`|G-D^2|\le(2\log2-1)D^4/N`$, hence moment convergence of the centered toll to $`(Z+h)^2-1-h^2`$. The child weights tend to $`(1/2,1/2)`$ in all moments.

Write $`\lambda=h^2`$ and $`W_\lambda`$ for the centered solution with these deterministic weights and this limiting toll. An explicit realization uses independent standard normals,
```math
 W_\lambda=\sum_{j\ge0}2^{-j}\sum_{i=1}^{2^j}
    \big((Z_{ji}+\sqrt\lambda)^2-1-\lambda\big).
```
The sum converges in mean square by independence and the summability of $`2^{-j}`$. Its cumulant generating function near the origin, and for complex $`z`$ with $`\Re z<1/2`$, is
```math
 K_\lambda(z)=A(z)+\lambda B(z),\quad
 A(z)=\sum_{j\ge0}\left[-z-\tfrac{2^j}{2}\log(1-2z/2^j)\right],\quad
 B(z)=\sum_{j\ge0}\frac{2z^2}{2^j(1-2z/2^j)} .
```
The independent normal-square transforms give these series, which converge locally uniformly by their quadratic remainders. For each real tilt below $`1/2`$, a slightly larger exponential moment of the partial sums bounds them uniformly in $`L^{1+\epsilon}`$ after exponentiation. This justifies the transform of the infinite sum. The noncentral chi-square at the root has its own density shape analysis in [Yu, *The Shape of the Noncentral Chi-square Density*](https://arxiv.org/abs/1106.5241). Here the sign in question concerns the convolution over all levels.

Expanding the finite-parameter fixed point at each moment order $`n\ge2`$ gives the unknown moment with denominator $`1-\mathbb E(U^n+(1-U)^n)\to1-2^{1-n}`$. All lower-order coefficients converge by the toll and weight estimates. Induction therefore gives convergence of every moment of $`2NY`$ to that of $`W_\lambda`$. The latter has an exponential moment about zero and hence is moment-determinate, proving weak convergence.

For the second regime put $`V=\sqrt{N/(p(1-p))}(U-p)`$. Its moments $`b_k`$ satisfy
```math
 (1+k/N)b_{k+1}
 =k\left[b_{k-1}+\frac{1-2p}{\sqrt{Np(1-p)}}b_k\right],\qquad k\ge1 .
```
This is the same integration by parts as above, centered at $`p`$. Thus $`V`$ converges to a standard normal in distribution and moments. Uniformly over compact subsets for $`p`$, one has $`|H(u)-H(p)-H'(p)(u-p)|\le C(u-p)^2`$ on $`[0,1]`$. Near $`p`$ this is Taylor's theorem, and away from $`p`$ the ratio is bounded by compactness. Since $`\sqrt N |H'(p)|\to\infty`$ when $`|\eta|\to\infty`$, the centered toll of $`\sqrt{2N}\,Y/|H'(p)|`$ differs from $`-\operatorname{sgn}(H'(p))\sqrt{2p(1-p)}V`$ by a term tending to zero in every fixed $`L^r`$. On taking a subsequence with $`p\to p_0\in(0,1)`$, the limiting deterministic child weights are $`p_0,1-p_0`$ and the limiting toll is normal of variance $`2p_0(1-p_0)`$. The centered unit normal solves this limiting equation. Moment induction as before, with denominator tending to $`1-p_0^n-(1-p_0)^n`$, proves the stated convergence along arbitrary sequences.

Both weak limits give uniform convergence of every fixed spatial derivative of the densities. To see this along any of the preceding subsequences, weak convergence gives uniform convergence of characteristic functions on bounded frequency intervals. Each limiting characteristic function has modulus strictly below one at nonzero frequency, by the independent continuous root toll. Choose a fixed $`\delta\in(0,1/2)`$ such that both split fractions exceed $`\delta`$ with probability uniformly bounded below along the sequence. On a compact band $`T\le |t|\le T/\delta`$ start with a common strict characteristic function bound less than one. The [Fourier contraction](split-shape.md#analyticity-and-strict-positivity) then gives $`|\phi(t)|\le C e^{-c|t|}`$ uniformly. The proof only uses modulus one of the real toll multiplier, the sum of child weights and that common splitting probability. Fourier inversion and dominated convergence give the claim. This reasoning also works for sequences of limiting $`W_\lambda`$ with $`\lambda`$ varying in a compact interval. Positivity of the limit density at the witness follows directly from the calculation below.

## Checking the witness by tilted Fourier inversion

Fix $`t=1/4`$, $`x=23/2`$ in the $`W_\lambda`$ coordinates. For $`j=0,1,2`$ define
```math
 I_j(\lambda)=\Re\int_0^\infty (-iy)^j
     e^{-iyx+A(t+iy)-A(t)+\lambda(B(t+iy)-B(t))}\,dy .
```
Then $`I_j/\pi`$ are the tilted density and its first two derivatives at $`x`$. The log curvature is unchanged by the tilt. The [verifier](../scripts/check_asymmetric_beta_limit.py) bounds $`(I_0I_2-I_1^2)/I_0^2`$ below by $`1.88\cdot10^{-7}`$ on $`[0,0.47]`$. See the [recorded output](../results/asymmetric-beta-limit.txt). A contrary sequence of finite-parameter signs with $`N\to\infty`$ would have a subsequence with $`\eta`$ convergent, and the density and its first two derivatives would converge at this very point. This contradiction proves the spatial witness theorem uniformly over the stated band.

For reproducibility, retain levels $`0,\ldots,11`$ in $`A,B`$ directly. For levels from $`J=12`$ onward, the degree-$`k`$ coefficients at zero, $`k\ge2`$, are
```math
 \frac{2^J}{2(1-2^{1-k})}\left(\frac{2}{2^J}\right)^k
 \quad\text{for }B,\qquad \frac1k\text{ times this for }A .
```
After degree 16 the error of either series is at most $`2^J r^{17}/(1-r)`$ for $`r=2|z|/2^J<1`$. All transforms in the finite quadrature fit this disk.

For $`y\ge\Omega=32`$, use the modulus of the first nine central square factors,
```math
 D(y)=\prod_{j=0}^8\big(1+(2y/(2^j-2t))^2\big)^{-2^j/4}.
```
Every remaining central factor costs at most one. The noncentrality factor has modulus at most one as well. Indeed $`B(z)`$ is a sum of terms $`2^j[(1-2z/2^j)^{-1}-1-2z/2^j]/2`$, each representing a centered compound Poisson exponential-jump contribution, so $`\Re(B(t+iy)-B(t))\le0`$ termwise. The logarithmic slope $`s=-yD'(y)/D(y)`$ increases with $`y`$, hence the omitted $`j`$th integral costs at most $`\Omega^{j+1}D(\Omega)/(s(\Omega)-j-1)`$.

On $`[0,32]`$ use 16-point Gauss–Legendre quadrature on cells of width $`1/16`$. On complex frequency circles of radius $`1/8`$ around their centers the integrands have modulus at most $`33^j e^{x/8}\exp(K_\lambda(t+1/8)-K_\lambda(t))`$ by positivity and monotonicity of the centered real transform on positive tilts. The Taylor remainder beyond degree 31, integrated for both the integral and the positive quadrature, costs at most this bound times $`2\Omega\,4^{-32}/(1-1/4)`$.

Finally divide $`[0,0.47]`$ into intervals of width at most $`0.03`$. At every frequency node expand the noncentrality exponential through degree 12 about the lower endpoint. With $`b=B(t+iy)-B(t)`$ and displacement $`0\le d\le0.03`$, the absolute remainder for $`e^{db}`$ is at most $`|db|^{13}/13!`$ by the integral Taylor formula and $`\Re b\le0`$. Accumulating the quadrature polynomials first preserves cancellation before interval evaluation over the parameter. Subdivide the parameter intervals until $`I_0>0`$ and the curvature lower bound is verified. All comparisons use outward ball arithmetic.
