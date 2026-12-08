# A split-tree family with one peak or infinitely many

**Research note · 8 December 2026.** Proposed proofs awaiting independent review. The parameter $`p`$ here is a probability of sending all mass to one child. It is unrelated to the shape parameter of a beta distribution.

Fix $`b\ge2`$ and $`0<p<1`$. With probability $`p`$ place all mass on a uniformly selected child. Otherwise give all $`b`$ children equal mass. This is in the [Broutin–Holmgren model](https://arxiv.org/pdf/1102.2541#page=5), which allows geometric strings of unary steps. The [general regularity argument](split-shape.md) gives a positive analytic density.

**Results for the centered limit.**

* For every $`b`$, there are infinitely many strict local maxima if $`0<p\le1/400`$. The example uses just two split shapes and a single fixed parameter.
* For each fixed $`b`$ there is exactly one peak for $`p`$ sufficiently close to one. For $`b=2`$ there are only finitely many peaks throughout $`7/8\le p<1`$.
* The density is never log-concave for $`0<p<1`$.
* The periodic function below gives an exact test for infinitely many peaks at every $`(b,p)`$, including the equality case. In the finite regime the [general moment criterion](peak-criteria.md) distinguishes the possible counts. We do not claim a single critical parameter.

## Removing the unary steps

Set $`\lambda=-\log p`$, $`\eta=p/(1-p)`$ and $`\Pr(G=j)=(1-p)p^j`$ for $`j\ge0`$. The mean entropy is $`(1-p)\log b`$. Each unary step adds one and the next balanced step adds $`-\eta`$. Thus
```math
 X\stackrel d=G-\eta+b^{-1}\sum_{i=1}^b X_i .
```
All terms on the right are independent. We work with $`Y=\lambda X`$, with density $`f`$, and $`D=\lambda(G-\eta)`$. Write $`R=b^{-1}\sum_i Y_i`$ with density $`r`$, and let $`w`$ be the density of $`Y+\lambda\eta=\lambda G+R`$. Rescaling and shifting preserve the count and log-concavity. The moment generating functions are specified by
```math
 M_D(z)=e^{-\lambda\eta z}\frac{1-p}{1-p e^{\lambda z}},
 \qquad M_R(z)=\prod_{j\ge1}M_D(z/b^j)^{b^j}\quad(\operatorname{Re}z<b).
```
The product follows by iteration, since the centered residual transform at depth $`n`$ raised to $`b^n`$ tends to one. The tail of the log product converges locally uniformly by the quadratic bound at zero. There are no zeros in that half-plane. All derivatives of $`r`$ decay at any exponential rate less than $`b`$ on the right and at every fixed exponential rate on the left, by convolution and the tilted estimates for $`f`$.

## A periodic test for infinitely many peaks

Define the strictly positive $`\lambda`$-periodic function
```math
 A(x)=(1-p)\sum_{k\in\mathbb Z} e^{x-k\lambda} r(x-k\lambda),
 \qquad B(x)=A'(x)-A(x).
```
These are functions of the split parameters alone. With $`\omega_n=2\pi n/\lambda`$ the Fourier coefficients are
```math
 \widehat A_n=\frac{1-p}{\lambda}M_R(1-i\omega_n),\qquad
 \widehat B_n=(i\omega_n-1)\widehat A_n .
```
Integrate termwise over one period. Exponential decay at both ends justifies this and differentiation. Since $`\widehat A_1\ne0`$, $`A`$ is nonconstant. From the geometric sum,
```math
 e^x w(x)=A(x)+O(e^{-cx}),\qquad
 e^x w'(x)=B(x)+O(e^{-cx})
 \quad (x\to+\infty)
```
for any fixed $`0<c<b-1`$. In fact the errors are minus the terms with $`k<0`$ in the corresponding full sums.

Log-concavity would make $`w'/w`$ nonincreasing. Along successive periods this ratio tends to $`A'/A-1`$, a nonconstant periodic profile. This is impossible for a monotone function.

We claim
```math
 \boxed{\quad\#\{\text{peaks}\}=\infty
 \quad\Longleftrightarrow\quad \max_{0\le x\le\lambda} B(x)\ge0.\quad}
```
The left tail is eventually increasing by the proof below. On compact sets there are only finitely many critical points by analyticity. If $`\max B<0`$ the right tail eventually decreases. If $`\max B>0`$ the result follows from opposite derivative signs recurring in each sufficiently late period, since the mean of $`B`$ is negative.

For equality we show that $`r'(x)<0`$ eventually. Let $`g(x)=e^x f(x)`$ and $`d(x)=e^x f'(x)`$. At positive infinity these equal a positive periodic function $`A_0`$ and a nonpositive, nonzero periodic function $`B_0`$ respectively, up to exponentially decreasing errors. They are translates and positive multiples of the profiles above. Both decay exponentially as $`x\to-\infty`$. We have
```math
 e^z(f^{*b})'(z)=(d*g^{*(b-1)})(z).
```
Replace the factors by their periodic profiles cut off below zero. For $`z\to+\infty`$ this costs $`O((1+z)^{b-2})`$ because each error is exponentially integrable with all polynomial weights, while a convolution of $`l`$ bounded half-line factors is $`O((1+z)^{l-1})`$ on the positive axis. The main integral is negative of order at least $`z^{b-1}`$ in magnitude. Indeed bound each $`A_0`$ below by its positive minimum and integrate $`-B_0`$ on $`[0,z/2]`$, leaving a simplex factor $`(z-u)^{b-2}/(b-2)!`$. Thus $`r'(x)=b^2(f^{*b})'(bx)<0`$ eventually. At each late zero of $`B`$ the exact identity
```math
 e^x w'(x)=B(x)-(1-p)\sum_{k\ge1}e^{x+k\lambda}r'(x+k\lambda)
```
now gives a positive derivative. Negative derivatives also recur. This proves the boundary case.

## Explicit parameter bounds

If $`B\le0`$, then $`|\widehat B_1|\le-\widehat B_0`$, hence
```math
 -\log(|\widehat A_1|/\widehat A_0)\ge
 D_*(\lambda)=\tfrac12\log(1+4\pi^2/\lambda^2).
```
Writing $`q_j=p^{1-b^{-j}}`$, the left side equals
```math
 \frac12\sum_{j\ge1} b^j\log\left(
 1+\frac{4q_j\sin^2(\pi/b^j)}{(1-q_j)^2}\right).
```
For $`b=2`$ separate $`j=1`$ and bound the remaining sines by their arguments. For $`b\ge3`$ use that bound throughout. Using $`\log(1+x)\le x`$ gives respective upper bounds
```math
 \frac{4\sqrt p}{(1-\sqrt p)^2}
 +\frac{\pi^2p^{3/4}}{(1-p^{3/4})^2},
 \qquad
 \frac{\pi^2p^{2/3}}{(1-p^{2/3})^2}.
```
At $`p=1/400`$ both are below $`0.336`$ and $`D_*>0.36`$ (use $`3.14<\pi<22/7`$ and $`5.99<\log400<6`$). As $`\lambda`$ increases, the logarithmic derivatives of the upper bounds are at most $`-1/2`$, whereas that of $`D_*`$ is at least $`-2/\lambda>-1/2`$. This proves the infinite-peak range.

For binary splits and integer $`n\ge1`$ take $`j=1+\lceil\log_2 n\rceil`$. Then $`\sin^2(\pi n/2^j)\ge1/2`$ and $`2^{j-1}\ge n`$. Using just this layer gives $`|\widehat A_n|/\widehat A_0\le v^n`$ for $`v=(1-p)^2/(1+p^2)`$. Consequently
```math
 \frac{B(x)}{\widehat A_0}\le
 -1+\frac{2v}{1-v}+\frac{4\pi v}{\lambda(1-v)^2}<0
 \quad(p\ge7/8),
```
using $`v\le1/113`$ and $`v/\lambda\le8/113`$.

## Uniform control and the one-peak regime

Fix $`b`$ and any finite $`L>0`$. Include $`\lambda=0`$ by taking $`D_0=E-1`$ for a unit-mean exponential $`E`$. We detail uniform estimates on $`0\le\lambda\le L`$ to rule out small extra modes escaping to infinity.

**Compact tilts.** The law of $`Y`$ is the mean-square sum over levels $`j\ge0`$ of $`b^j`$ independent copies of $`b^{-j}D`$. At zero use the same series with $`D_0`$. The transforms of $`D`$ converge locally uniformly to $`e^{-z}/(1-z)`$ for $`\operatorname{Re}z<1`$ as $`\lambda\downarrow0`$. Their centered log transforms are uniformly $`O(|z|^2)`$ near zero. The product over levels therefore gives jointly continuous transforms and derivatives on compact subsets of that half-plane, also at zero. For the series this follows by uniform integrability using a slightly larger real argument of the same sign.

For $`t`$ in a compact real interval below 1 containing zero, write $`\phi_t`$ for the characteristic function of $`Y`$ tilted at $`t`$. Its variance is uniformly bounded below and its third absolute moment uniformly bounded above by compactness. Thus for small fixed $`h>0`$ its modulus is uniformly less than one on $`h\le|u|\le bh`$. The inequality $`|\phi_t(u)|\le|\phi_{t/b}(u/b)|^b`$ gives uniform exponential decay at large frequencies by iteration. This proves uniform boundedness and continuity in the parameters of tilted densities and their derivatives, by Fourier inversion. For $`R`$ the same conclusions apply at tilts below $`b`$ since its tilted characteristic function is $`\phi_{t/b}(u/b)^b`$.

**Left tail.** Put $`s=Nu`$ with $`N=b^n`$ and $`1\le u\le b`$. Tilt $`Y`$ at $`-s`$ and center at its tilted mean $`m_s`$. The variable $`\sqrt N(Y-m_s)`$ under this tilt is a sum of two independent centered parts. Below the first $`n`$ levels we have $`N`$ independent copies of the tilt of $`Y`$ at $`-u`$, each centered and divided by $`\sqrt N`$. The other part consists of the first $`n`$ levels. Its variance is bounded uniformly since at tilt $`-v`$ the variance of $`D`$ is
```math
 \frac{\lambda^2}{4\sinh^2(\lambda(1+v)/2)}\le(1+v)^{-2}
```
with the continuous convention at zero. Thus the variance contribution is at most $`N\sum_{j<n}b^{-j}(1+s/b^j)^{-2}=O(1)`$.

The normalized sum of the $`N`$ copies has density converging uniformly to its Gaussian approximation and bounded first derivative, uniformly over parameters. To verify this, the centered single-copy characteristic functions have expansion $`1-\sigma^2 t^2/2+O(|t|^3)`$ uniformly near zero, with variance in a compact positive interval. After taking the $`N`$th power at $`t/\sqrt N`$ this gives Gaussian domination for $`|t|\le h\sqrt N`$. Away from zero the single-copy modulus is uniformly below one on compact frequency bands by the density and compactness, and uniformly exponentially small at infinity. Changing variables back to the single-copy frequency bounds the complementary integrals with weights $`1+|t|`$ by an exponentially small quantity. Fourier inversion gives the claim.

The independent remaining part puts at least half its mass on a common compact interval by the variance bound. Hence the combined density at zero is bounded below by a positive constant, and its first derivative is bounded. Undoing the tilt yields
```math
 f'(m_s)/f(m_s)=s+O(\sqrt N)>0
```
for all sufficiently large $`s`$ uniformly. The tilted means decrease continuously to $`-\infty`$ because the support is unbounded below. This support property also holds at zero by the series, since arbitrarily many initial levels can each contribute less than $`-1/2`$ and the independent remainder has vanishing variance. Compactness at one fixed large $`s`$ gives a common left cutoff.

**Right tail for small positive $`\lambda`$.** The functions $`z\mapsto e^z r'(z)`$ and their first derivatives are bounded by a common integrable exponential envelope by the compact tilt estimates for $`R`$. The full sum defining $`B`$ is a Riemann sum for
```math
 \int_{\mathbb R}e^z r'(z)\,dz=-M_R(1)\le-1
```
times $`(1-p)/\lambda`$, with error $`O(\lambda)`$ uniformly in phase. This follows by bounding the error on each interval by its length times the integral of the absolute derivative there. The omitted half of the sum in $`e^xw'(x)`$ is $`O(e^{-cx})`$ uniformly since $`(1-p)\sum_{k\ge1}e^{-ck\lambda}`$ stays bounded. Also $`\lambda\eta\le1`$. This gives a common right cutoff beyond which $`f'<0`$ for all small positive $`\lambda`$.

**On the remaining compact set.** At $`\lambda=0`$ both $`Y`$ and $`R`$ are sums of independent centered and rescaled exponential variables. Their densities are log-concave by convolution and passage to the weak limit. Alternatively the finite convolutions preserve log-concavity by the marginal theorem, and the defining log-concavity inequality for interval probabilities passes to the limit and then to the continuous densities. They are positive and analytic by the Fourier bound and convolution. In particular $`r_0`$ is strictly unimodal. The limiting density satisfies $`f_0'(x)=r_0(x+1)-f_0(x)`$ by the exponential convolution. At its unique mode $`m`$ we must have $`r_0'(m+1)<0`$, since on or before the mode of $`r_0`$ the preceding exponential average is strictly below the endpoint value. Thus $`f_0''(m)=r_0'(m+1)<0`$. The derivatives of $`f_0`$ have the strict first-derivative signs off the mode by log-concavity and analyticity. Uniform convergence through two derivatives, already proved, preserves the signs away from a small mode neighborhood and strict concavity in it. Together with the two tail cutoffs this proves exactly one peak for $`p`$ sufficiently close to one.
