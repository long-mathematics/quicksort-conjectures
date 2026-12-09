# Curvature of the critical beta-splitting entropy limit

Write $`Y_a=\mu_aX_a`$ in entropy units. Let $`Y_0`$ be its weak limit as $`a\downarrow0`$, and let $`f_a`$ be the corresponding density, including at $`a=0`$. Write $`M(z)=\mathbb E e^{zY_0}`$ and $`\lambda=\zeta(2)`$. We use the existence of the entire transform, the compensated split equation, and uniform convergence of the densities and their derivatives proved in the [endpoint note](beta-zero.md).

**Theorem.** In entropy units, on $`I=[-21/8,5]`$ the endpoint log density satisfies $`(\log f_0)''<-0.034`$. The interval contains more than $`99.945\%`$ of the probability, and $`\mathbb P(Y_0\le-21/8)<5.08\cdot10^{-7}`$. The endpoint scores satisfy $`(\log f_0)'(-21/8)>14.35`$ and $`(\log f_0)'(5)<-2.15`$. Writing $`r_0=(\log f_0)'`$, the verifier also gives $`r_0(-11/64)<-0.19`$, $`r_0(0)<-0.4`$, $`r_0(3)<-1`$ and $`r_0(9/2)<-2`$. At the left endpoint $`f_0(-21/8)<8.098\cdot10^{-6}`$. Thus the density has a unique critical point in $`I`$, a strict local maximum. These strict inequalities and the critical-point conclusion hold on the same interval for every sufficiently small positive $`a`$. The proof gives no explicit parameter radius. [Verification transcript](../results/beta-zero-window.txt)

## Computing the moments

Put $`c_j=[z^j]\Gamma(j+z)M(z)`$ for $`j\ge1`$. For $`n\ge2`$,
```math
 [z^n]\Gamma(n+z)\big(\psi(n+z)+\gamma-\lambda z\big)M(z)
    =\frac12\sum_{j=1}^{n-1}c_jc_{n-j}.
```
Indeed, in the [positive-parameter gamma identity](critical-right-finite.md) move the two endpoint terms of the convolution to the left. With $`c_{a,j}=[z^j]\Gamma(a+j+z)M_a(z)`$ the identity becomes
```math
 [z^n]\left(e^{-\mu_a z}\Gamma(2a+n+z)
   -\frac{2\Gamma(2a)}{\Gamma(a)}\Gamma(a+n+z)\right)M_a(z)
  =\frac{\Gamma(2a)}{\Gamma(a)^2}\sum_{j=1}^{n-1}c_{a,j}c_{a,n-j}.
```
Divide by $`a`$. Use $`\mu_a/a\to\lambda`$, $`2\Gamma(2a)/\Gamma(a)=1-\gamma a+O(a^2)`$, and locally uniform convergence of $`M_a`$ at zero. The multiplier in parentheses has zero constant term in the parameter expansion. Only continuity of $`M_a`$ at the endpoint enters the limit.

For computation set $`b(z)=\Gamma(1+z)M(z)`$, $`h(z)=\psi(1+z)+\gamma-\lambda z`$, $`p_n(z)=\prod_{k=1}^{n-1}(1+z/k)`$ and $`d_n=[z^n]p_n b`$. Division by $`(n-1)!`$ gives
```math
 [z^n](p_n'+p_n h)b
 =\frac{1}{2(n-1)}\sum_{j=1}^{n-1}
       \frac{d_jd_{n-j}}{\binom{n-2}{j-1}} .
```
The coefficient of the new unknown $`b_n`$ is $`p_n'(0)=\sum_{k=1}^{n-1}1/k`$. We start with $`b_0=1`$ and $`b_1=-\gamma`$. The verifier computes this triangular recurrence using Arb and returns the coefficients of $`b/\Gamma(1+z)`$.

## Bounds for the real transform

For $`s\ge0`$ we have $`M(-s)\le\exp(3s\log(1+s))`$. The same bound holds for any centered finite-variance binary split limit in entropy units with the finite-depth construction. To see this, put $`v=1-u`$, $`H=-u\log u-v\log v`$, $`\Phi(s)=s\log(1+s)`$ and $`\Delta=\Phi(s)-\Phi(su)-\Phi(sv)`$. We claim
```math
 x-\log(1+x)\le3\Delta,\qquad x=sH.
```
For $`s\le4`$, use $`\log(1+y)\ge y/(1+y)`$ to get $`\Delta\ge 2s^2uv/(1+s)`$. Also $`H\le2\log(2)\sqrt{uv}`$. Indeed the derivative of $`H/\sqrt{uv}`$ has the sign of $`v\log v-u\log u`$. On $`[0,1/2]`$ this last expression vanishes at the endpoints, and its derivative $`-2-\log(uv)`$ changes sign once. Now $`x-\log(1+x)\le x^2/2\le(1+s)\log^2(2)\Delta`$.

For $`s\ge4`$ let $`w=s\min(u,v)`$. If $`w\ge1`$, each $`r\in\{su,sv\}`$ satisfies $`(1+s)/(1+r)\ge\sqrt{s/r}`$, since $`(s-r)(sr-1)\ge0`$. Thus $`\Delta\ge x/2`$. Otherwise put $`L=\log(1+s)`$. The inequalities $`-(1-u)\log(1-u)\le u`$ and symmetry give $`x\le wL+w(1-\log w)`$. The function $`x-\log(1+x)`$ is increasing and 1-Lipschitz, so it is bounded above here by $`wL+w^2(1-\log w)^2/2\le w(L+2/e)`$. Also $`\Delta\ge w(L-\log2)`$ and $`L+2/e\le3(L-\log2)`$ for $`L\ge\log5`$. This proves the claim, with the endpoint splits obtained by continuity.

If the two children satisfy the proposed transform bound, the parent transform divided by $`e^{3\Phi(s)}`$ is at most $`\mathbb E e^{-s\mu+sH-3\Delta}\le e^{-s\mu}(1+s\mu)\le1`$, where $`\mu=\mathbb E H`$. Start the recursion with zero children and pass to the distributional limit by Fatou's lemma, then to $`a=0`$.

On $`0\le s\le3`$ we also have $`M(s)\le G(s)=\exp(3(e^s-1-s))`$. It holds strictly just to the right of zero since $`\mathrm{Var}Y_0=2\zeta(3)-\zeta(2)<3`$. At a first contact the compensated split equation and $`M(su)M(sv)\le G(su)G(sv)`$ would imply
```math
 \int_0^{1/2}\left(1-\exp\{-sH-3(e^{su}-1)(e^{sv}-1)\}\right)
                 \frac{du}{uv}\le\lambda s .
```
For $`0<s\le1/4`$ the reverse strict inequality holds pointwise relative to $`sH`$ in the integrand. Indeed $`-\log(1-x)-x\le x^2/(2(1-x))<3s^2uv`$ for $`x=sH`$, using $`H^2\le4uv`$ and $`x\le(\log2)/4`$. Integrating $`sH`$ against the folded measure gives $`\lambda s`$. On $`[1/4,3]`$ the verifier proves a positive margin by lower rectangular sums. It subdivides $`s`$ in steps of $`1/256`$ and $`u`$ in steps of $`1/1024`$, and omits the first $`u`$ cell. The numerator increases with $`s`$ and with $`u`$ on the folded half. For the product of exponentials this follows by differentiating $`e^s+1-e^{su}-e^{sv}`$. The weight $`1/(uv)`$ decreases, so each lower bound uses its right endpoint.

## First-contact Fourier bound

Let $`\phi(t)=M(it)`$. On the disk with real diameter $`[-512,3]`$ the preceding estimates imply
```math
 |e^{19z}M(z)|\le C=\exp(57+3(e^3-4)).
```
Indeed $`3\log513<19`$, and $`|M(z)|\le M(\Re z)`$. Set $`q=2\cdot3\cdot512/515`$, $`p=509/515`$ and $`w=z/(q-pz)`$. This maps the disk to the unit disk and takes zero to zero. After forming its Taylor polynomial in $`w`$ through degree $`N`$, Cauchy's estimate bounds the error by $`C|w|^{N+1}/(1-|w|)`$. Undoing the exponential factor has modulus one on the imaginary axis. We use the existing [disk polynomial routine](../scripts/beta_transform_coefficients.py).

Take $`T=16`$, $`N=2400`$, $`c=0.45`$ and $`F(t)=e^{ct}|\phi(t)|`$. For $`0\le t\le T`$, on cells of width $`h=1/32`$ evaluate $`\phi`$ at five Chebyshev roots and interpolate through degree four. The sum of absolute cardinal functions is at most three by cosine orthogonality and Cauchy–Schwarz, so the modulus of the interpolant is bounded by its middle-node modulus plus three times the largest displacement from that node. The complex interpolation remainder is at most $`h^5(1+\mathbb E Y_0^6)/5!`$ by the integral formula for divided differences and $`|\phi^{(5)}|\le\mathbb E|Y_0|^5`$. Multiply by the exponential at the right endpoint to obtain cell bounds for $`F`$.

Let $`B`$ be the largest cell bound on $`[T/2,T]`$ and $`A`$ an outward-rounded upper bound for $`2B^2`$. The verifier checks $`A<B`$ and $`F(T)<A`$. We claim $`F(t)<A`$ for $`t>T`$. If it first reaches $`A`$ at $`t`$, divide the endpoint equation at $`it`$ by $`\phi(t)`$, take its real part and use the triangle inequality. The compensation term has zero real part. Fold the dislocation measure and set $`s=tu`$ to get
```math
 0\le \int_0^{t/2}\left(\frac{F(s)F(t-s)}{A}-1\right)
        \frac{ds}{s(1-s/t)} .
```
These integrals converge at zero by differentiability of $`\phi`$ and integrability of $`H/(uv)`$. On $`s\ge T/2`$ both children have bound $`B`$, so this part is nonpositive. On $`s<T/2`$ the second child's bound is $`\max(A,\sup_{[T-s,T]}F)`$. For the first cell $`0\le s\le h`$ the verifier checks $`\sup_{[T-h,T]}F<A`$. Using $`|\phi(s)|\le1`$ bounds that cell's integral by $`hc e^{ch}/(1-h/T)`$. On any other cell $`[l,r]`$, let $`d`$ upper-bound the expression in parentheses. The contribution is at most
```math
 (r-l)\left(\frac{\max(0,d)}{l(1-r/T)}+\frac{\min(0,d)}r\right).
```
The sum of these bounds is strictly negative, a contradiction. The tails of the absolute Fourier integrals of orders $`j=0,1,2`$ are therefore at most $`A\int_T^\infty t^j e^{-ct}\,dt`$.

## Inverting and transferring the curvature bound

Use the eight Gauss–Legendre nodes with positive weights in each cell of width $`1/8`$ on $`[0,T]`$. For the $`j`$-th Fourier integral the integrand is the real part of $`(-it)^j\mathbb E e^{it(Y_0-x)}`$. Taylor expansion of the exponential about each cell midpoint through degree 13 gives a polynomial of degree at most 15, integrated exactly by the rule. For $`|x|\le7`$, positivity of the weights bounds the difference between integral and rule by
```math
 2 T^{j+1}(1/16)^{14}\,2^{13}
             \big(\mathbb E Y_0^{14}+7^{14}\big)/14! .
```
On spatial cells of length $`1/32`$, expand the quadrature sum about the midpoint through degree 12 in position. The error is bounded by $`T^{j+1}(T/64)^{13}/13!`$, since the oscillatory factor has modulus one on the real line. Evaluate each spatial polynomial on 32 closed subcells, with all three errors included. Fourier inversion gives three simultaneous real balls $`P,Q,R`$ for $`\pi f_0,\pi f_0',\pi f_0''`$. On every subcell the verifier checks $`P>0`$ and that the upper endpoint of $`R/P-(Q/P)^2`$ is negative. It bounds the endpoint scores by $`Q/P`$, the left endpoint density by $`P/\pi`$, and sums subcell lower bounds for $`P/\pi`$ to bound the probability.

For the left-tail probability at $`x=-21/8`$, the same Gauss nodes bound the integral in
```math
 \mathbb P(Y_0\le x)=\tfrac12-
   \frac1\pi\int_0^\infty \Im\{e^{-itx}\phi(t)\}\,\frac{dt}{t}.
```
This follows by inserting $`e^{-\epsilon t}`$, integrating $`\sin(tz)/t`$ to get $`\arctan(z/\epsilon)`$ and passing to the limit using the integrable Fourier tail and the absence of an atom at $`x`$. The integrand equals $`\mathbb E[(Y_0-x)\int_0^1\cos(rt(Y_0-x))\,dr]`$ at every real $`t`$, including by continuity at zero. Its 14th derivative is bounded by $`\mathbb E|Y_0-x|^{15}/15`$. The absolute moment here is at most $`2^{14}(1+\mathbb E Y_0^{16}+|x|^{15})`$. The degree-13 Taylor remainder therefore bounds the quadrature error by $`2T(1/16)^{14}2^{14}(1+\mathbb E Y_0^{16}+|x|^{15})/15!`$. The part above $`T`$ is bounded by $`A e^{-cT}/(cT)`$ before division by $`\pi`$. Weak convergence and continuity of the endpoint distribution function preserve the strict probability bound for small positive parameters. [Gil-Pelaez, *Note on the inversion theorem*](https://doi.org/10.1093/biomet/38.3-4.481)

Strict decrease of the score $`f_0'/f_0`$ and its opposite endpoint signs prove the critical-point statement. Positivity of $`f_0`$, strict negativity of the log curvature on this compact interval and uniform convergence through derivative order two carry these inequalities to all sufficiently small positive parameters. The same convergence controls the probability of the fixed interval by integration. The [one-sided score comparison](gaussian-endpoint.md#where-a-subcritical-return-near-zero-would-have-to-occur) combines these bounds with the stationary split equation to localize every possible return near zero to the far left.

Run `python scripts/check_beta_zero_window.py` from the repository root with python-flint 0.9.0. The [verifier](../scripts/check_beta_zero_window.py) regenerates every table directly from the split law.
