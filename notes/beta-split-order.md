# Comparing symmetric beta splits

Write $`U_a\sim\mathrm{Beta}(a,a)`$, $`H(u)=-u\log u-(1-u)\log(1-u)`$ and $`\mu_a=\mathbb EH(U_a)`$. In entropy units the centered limiting law satisfies
```math
 Y_a\overset d=\mu_a-H(U_a)+U_aY_{a,1}+(1-U_a)Y_{a,2}.
```
The two children are independent copies, independent of the split. We derive two couplings of the split parameter and identify the signed remainder after its variance contribution is removed. A fourteenth-moment certificate rules out independent additive increments of the centered limit between $`12`$ and the [critical parameter](beta-transition.md).

## Two exact couplings

Put $`T_a=-\log(4U_a(1-U_a))`$ and $`D_a=|2U_a-1|`$. Changing variables in the beta density gives $`e^{-T_a}\sim\mathrm{Beta}(a,1/2)`$ and $`D_a^2\sim\mathrm{Beta}(1/2,a)`$. For $`0<a<b`$ the following identities in law hold, each with independent factors or summands on its right.
```math
 D_b\overset d=D_a\sqrt{B},\qquad B\sim\mathrm{Beta}(a+1/2,b-a),
 \qquad T_a\overset d=T_b+J_{a,b}.
```
Here $`J_{a,b}`$ is compound Poisson with intensity measure
```math
 \nu_{a,b}(dx)=\frac{e^{-ax}-e^{-bx}}{x(1+e^{-x/2})}\,dx,\qquad x>0 .
```
For the product identity, the moments of $`D_a^2`$ and $`B`$ multiply to $`(1/2)_n/(b+1/2)_n`$. They determine the law on $`[0,1]`$. For the sum identity the beta integral gives
```math
 L_a(s)=\mathbb E e^{-sT_a}
 =\frac{\Gamma(a+s)\Gamma(a+1/2)}{\Gamma(a)\Gamma(a+s+1/2)}.
```
Differentiate the logarithm with respect to $`a`$. The digamma difference gives $`\partial_a\log L_a(s)=\int_0^\infty(1-e^{-sx})k_a(x)\,dx`$, where $`k_a(x)=e^{-ax}/(1+e^{-x/2})`$. Integrating in the parameter proves $`\log(L_a(s)/L_b(s))=-\int(1-e^{-sx})\,\nu_{a,b}(dx)`$. The intensity has finite mass by boundedness at zero and exponential decay at infinity. [Beta integral, DLMF 5.12.1](https://dlmf.nist.gov/5.12.E1) · [Digamma integral, DLMF 5.9.16](https://dlmf.nist.gov/5.9.E16)

In particular, for bounded measurable $`F`$,
```math
 \frac{d}{da}\mathbb E F(T_a)
 =-\int_0^\infty\mathbb E\big[F(T_a+x)-F(T_a)\big]\,k_a(x)\,dx .
```
Indeed $`\nu_{a-h,a}/h`$ tends in total variation to $`k_a(x)\,dx`$. The probability of at least two jumps is $`O(h^2)`$. This proves the left derivative and gives the right derivative by the same argument and continuity in total variation of the laws.

For fixed entropy centering, adding a jump at one node increases the output in increasing convex order. To see this, condition on the two child values $`y_1,y_2`$ and on $`T=t`$. Randomly assigning the larger split weight to a child gives two equally likely outputs $`c(t)\pm d(t)`$, where
```math
 c(t)=\mu_a-H(u(t))+(y_1+y_2)/2,\qquad
 d(t)=\sqrt{1-e^{-t}}\,|y_1-y_2|/2,\qquad
 u(t)=(1+\sqrt{1-e^{-t}})/2 .
```
Both $`c`$ and $`d`$ increase. For each increasing convex test function the two-point average increases with $`c`$ by monotonicity and with $`d`$ by convexity. Positive affine transformations through the ancestors preserve the comparison. Replacing the nodes successively therefore compares the uncentered negative entropy of the leaf masses at every fixed depth. The passage to centered limits involves the parameter-dependent translation $`n\mu_a`$ at depth $`n`$.

At depth $`n`$ the centered output has essential infimum $`n(\mu_a-\log 2)`$ and essential supremum $`n\mu_a`$. Equal splits realize the infimum by approximation, and repeatedly taking splits arbitrarily close to an endpoint approaches the supremum. The couplings give $`\mu_a<\mu_b`$ for $`a<b`$. Thus at finite depth the two centered laws are incomparable in convex order. Testing a call payoff between the two suprema excludes one direction, and testing a put payoff between the two infima excludes the other.

## Removing the contribution of variance

Hereafter all expectations refer to one parameter $`a`$. At the root put $`Z= \mu_a-H(U)+U Y_1+(1-U)Y_2`$, and let $`Z_x`$ use $`T+x`$ in place of $`T`$, with the same independent fair orientation. Write $`p=U(1-U)`$, $`q=\mathbb E[1-2p]`$, $`V=\mathbb E Y_a^2`$ and $`\phi(t)=\mathbb E e^{itZ}`$. Define
```math
 m_x=\mathbb E Z_x,\qquad d_x=\mathbb E Z_x^2-V,\qquad
 G_x(t)=\mathbb E e^{itZ_x}-\phi(t)-it m_x\phi(t).
```
The generator above gives $`\mu_a'=\int m_x k_a(x)\,dx`$. Differentiating the variance recursion $`V=\mathbb E(\mu_a-H)^2+qV`$ gives
```math
 \int_0^\infty d_x k_a(x)\,dx=-(1-q)V'.
```
For this calculation the root generator holds the child law fixed, and varying the root centering adds zero to the first derivative of the second moment since $`\mathbb E Z=0`$. Differentiating the two child variances separately adds $`qV'`$.

Let $`\mathcal T`$ denote the sum of the two child differentials in the [linearized split equation](split-response.md). The root source $`B`$ of that equation satisfies $`B=-\int G_x k_a(x)\,dx`$. The variance identity now gives a centered jump representation of the source for the remaining response.
```math
 B(t)+V't^2\mathbb E[p e^{itZ}]
 =-\int_0^\infty \left\{G_x(t)+
   \frac{d_x}{1-q}\,t^2\mathbb E[p e^{itZ}]\right\}k_a(x)\,dx .
```
Indeed $`(I-\mathcal T)(t^2\phi)=2t^2\mathbb E[p e^{itZ}]`$. Consequently the solution for $`\partial_a\phi+(V'/2)t^2\phi`$ is obtained by summing this source over all generations. Each integrand in braces is $`O(|t|^3)`$ at zero, uniformly in $`x`$, since $`G_x=-d_x t^2/2+O(|t|^3)`$ and $`\mathbb E p=(1-q)/2`$. All third absolute moments involved are uniformly bounded by the bounded toll and the two fixed child moments. The resulting cubic-norm series converges by $`\mathbb E[U^3+(1-U)^3]<1`$. The integrand is a signed Fourier response. The increasing convex order just proved controls tests on the root output, whereas the [contact condition](split-response.md) requires a sign after Gaussian differentiation and summation over the tree.

## An obstruction to convolution comparison

Suppose $`Y_a\overset d=Y_b+W`$, with $`W`$ independent of $`Y_b`$. Writing $`M_c(z)=\mathbb Ee^{zY_c}`$, independence and the existence of transforms near the origin give $`M_W=M_a/M_b`$ there. Every even Taylor coefficient must therefore be nonnegative. For $`F(a,b)=14![z^{14}]M_a(z)/M_b(z)`$ the [interval verifier](../scripts/check_beta_split_order.py) gives
```math
 \begin{aligned}
 -0.000082198 &< F(1,1.001) < -0.000082196,\\  -4.163\cdot10^{-15} &< F(12,b) < -4.160\cdot10^{-15}
 \quad (|b-12.0094953987258|\le10^{-13}).
 \end{aligned}
```
In particular the centered law at $`12`$ cannot be obtained from the critical law by adding independent noise in entropy units. Thus the exact independent split coupling does not pass through the recursion as an analogous additive convolution factorization. The sign of log curvature at subcritical parameters remains a separate question. [Recorded enclosures](../results/beta-split-order.txt)

For the certificate, compute the Taylor coefficients through degree 14 using the [gamma recurrence](critical-right-finite.md#taylor-coefficients-from-the-split-equation) at 600 bits. For the interval in $`b`$, use the five roots of $`T_5`$ after affine normalization of the bracket to $`[-1,1]`$. The [complex parameter disk estimate](critical-right-finite.md#interpolation-over-the-critical-parameter-bracket) gives $`|M_c(z)-1|\le0.01|z|^2`$ for $`|z|\le1`$ and $`|c-12.0094953987258| < 0.02`$. This includes $`c=12`$ and the Bernstein ellipse of radius $`\rho=10^6`$ in the normalized parameter. On $`|z|=1`$ the transform ratio is bounded by $`1.01/0.99 < 2`$, so Cauchy's estimate bounds $`|F(12,b)|`$ by $`K=2\cdot14!`$ throughout the ellipse. The Chebyshev coefficients of index $`j\ge1`$ have modulus at most $`2K\rho^{-j}`$. Interpolation at the five roots aliases each higher Chebyshev polynomial to zero or a signed polynomial of norm one, so the uniform interpolation error is at most $`4K\rho^{-5}/(1-\rho^{-1})`$. The total absolute value of the five cardinal polynomials is at most three by discrete cosine orthogonality and Cauchy–Schwarz. Applying that factor to the largest sample displacement from a common midpoint and adding the interpolation error gives the displayed enclosure.

The same obstruction holds in the original path-length units $`X_c=Y_c/\mu_c`$. An independent-increment comparison for $`X_a,X_b`$ would require $`F_r=14![z^{14}]M_a(z)/M_b(rz)\ge0`$ with $`r=\mu_a/\mu_b`$. The verifier gives $`-0.000123994 < F_r < -0.000123991`$ for the first pair and $`-4.285\cdot10^{-15} < F_r < -4.282\cdot10^{-15}`$ throughout the second bracket. The same analytic majorant applies to the varying $`r`$. Indeed $`|\mu'_b| < 0.003`$ on the parameter disk by the [mean bound](beta-transition.md#2-interpolation-in-the-split-parameter). Thus $`|\mu_b|\ge\mu_{a_0}-0.003\delta>\mu_{12}`$, where $`a_0`$ is the bracket center and $`\delta=10^{-13}(\rho+\rho^{-1})/2`$ is the maximum distance from that center on the ellipse. This ensures $`|rz|\le1`$ on $`|z|=1`$.
