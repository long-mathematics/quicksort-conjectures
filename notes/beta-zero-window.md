# Curvature of the critical beta-splitting entropy limit

Write $`Y_a=\mu_aX_a`$ in entropy units. Let $`Y_0`$ be its weak limit as $`a\downarrow0`$, and let $`f_a`$ be the corresponding density, including at $`a=0`$. Write $`M(z)=\mathbb E e^{zY_0}`$ and $`\lambda=\zeta(2)`$. We use the existence of the entire transform, the compensated split equation, and uniform convergence of the densities and their derivatives proved in the [endpoint note](beta-zero.md).

**Theorem.** In entropy units, on $`I=[-13/4,5]`$ the endpoint log density satisfies $`(\log f_0)''<-0.1124`$. The interval contains more than $`99.945\%`$ of the probability, and $`\mathbb P(Y_0\le-13/4)<5.493\cdot10^{-13}`$. The endpoint scores satisfy $`(\log f_0)'(-13/4)>27.07`$ and $`(\log f_0)'(5)<-2.15`$. Writing $`r_0=(\log f_0)'`$, the verifier also gives $`r_0(-11/64)<-0.19`$, $`r_0(0)<-0.4`$, $`r_0(3)<-1`$ and $`r_0(9/2)<-2`$. At the left endpoint $`f_0(-13/4)<1.69\cdot10^{-11}`$. Thus the density has a unique critical point in $`I`$, a strict local maximum. These strict inequalities and the critical-point conclusion hold on the same interval for every sufficiently small positive $`a`$. The proof gives no explicit parameter radius. [Verification transcript](../results/beta-zero-window.txt)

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

For $`s\ge0`$ the sharp binary comparison at the end of this note gives $`M(-s)\le(1+s\log^2 2)^s`$. We use the entropy inequality $`H(u)\le2\log(2)\sqrt{uv}`$, where $`v=1-u`$. Indeed the derivative of $`H/\sqrt{uv}`$ has the sign of $`v\log v-u\log u`$. On $`[0,1/2]`$ this expression vanishes at the endpoints, and its derivative $`-2-\log(uv)`$ changes sign once. The maximum of the ratio is therefore attained at the balanced split.

On $`0\le s\le4`$ we also have $`M(s)\le G(s)=\exp(3(e^s-1-s))`$. It holds strictly just to the right of zero since $`\mathrm{Var}Y_0=2\zeta(3)-\zeta(2)<3`$. At a first contact the compensated split equation and $`M(su)M(sv)\le G(su)G(sv)`$ would imply
```math
 \int_0^{1/2}\left(1-\exp\{-sH-3(e^{su}-1)(e^{sv}-1)\}\right)
                 \frac{du}{uv}\le\lambda s .
```
For $`0<s\le1/4`$ the reverse strict inequality holds pointwise relative to $`sH`$ in the integrand. Indeed $`-\log(1-x)-x\le x^2/(2(1-x))<3s^2uv`$ for $`x=sH`$, using $`H^2\le4uv`$ and $`x\le(\log2)/4`$. Integrating $`sH`$ against the folded measure gives $`\lambda s`$. On $`[1/4,3]`$ the verifier proves a positive margin by lower rectangular sums. It subdivides $`s`$ in steps of $`1/256`$ and $`u`$ in steps of $`1/1024`$, and omits the first $`u`$ cell. On $`[3,4]`$ it uses spacings $`1/64`$ and $`1/4096`$, respectively. The numerator increases with $`s`$ and with $`u`$ on the folded half. For the product of exponentials this follows by differentiating $`e^s+1-e^{su}-e^{sv}`$. The weight $`1/(uv)`$ decreases, so each lower bound uses its right endpoint.

## First-contact Fourier bound

Let $`\phi(t)=M(it)`$, $`L=4096`$, $`R=7/2`$, $`d=\log(1+L\log^2 2)`$ and $`N=2400`$. On $`|z|\le4`$ we have $`|M(z)|\le G(4)`$, by the bounds on the real transform and $`M(-4)<G(4)`$. Cauchy's bound gives an error at $`R`$ of at most $`G(4)(R/4)^{N+1}/(1-R/4)`$ for its ordinary moment polynomial. This verifies $`\log M(R)<30`$. On the disk with real diameter $`[-L,R]`$ it follows that
```math
 |e^{dz}M(z)|\le C=\exp(30+dR).
```
Indeed $`|M(z)|\le M(\Re z)`$, $`M(-s)\le e^{ds}`$ for $`0\le s\le L`$ and the positive transform increases. Set $`q=2LR/(L+R)`$, $`p=(L-R)/(L+R)`$ and $`w=z/(q-pz)`$. This maps the disk to the unit disk and takes zero to zero. After forming the Taylor polynomial of $`e^{dz}M(z)`$ in $`w`$ through degree $`N`$, Cauchy's estimate bounds the error by $`C|w|^{N+1}/(1-|w|)`$. Undoing the exponential factor has modulus one on the imaginary axis. We use the existing [disk polynomial routine](../scripts/beta_transform_coefficients.py).

Take $`T=24`$, $`c=0.45`$ and $`F(t)=e^{ct}|\phi(t)|`$. For $`0\le t\le T`$, on cells of width $`h=1/32`$ evaluate $`\phi`$ at nine Chebyshev roots and interpolate through degree eight. The sum of absolute cardinal functions is at most $`\sqrt{17}<5`$ by cosine orthogonality and Cauchy–Schwarz, so the modulus of the interpolant is bounded by its middle-node modulus plus five times the largest displacement from that node. The product of the nine node differences is bounded by $`h^9/2^{17}`$, by the leading coefficient and unit supremum of the Chebyshev polynomial. The complex interpolation remainder is at most $`h^9(1+\mathbb E Y_0^{10})/(2^{17}9!)`$ by the integral formula for divided differences and $`|\phi^{(9)}|\le\mathbb E|Y_0|^9`$. Multiply by the exponential at the right endpoint to obtain cell bounds for $`F`$.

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

Use the twelve Gauss–Legendre nodes with positive weights in each cell of width $`1/8`$ on $`[0,T]`$. For the $`j`$-th Fourier integral the integrand is the real part of $`(-it)^j\mathbb E e^{it(Y_0-x)}`$. Taylor expansion of the exponential about each cell midpoint through degree 21 gives a polynomial of degree at most 23, integrated exactly by the rule. For $`|x|\le7`$, positivity of the weights bounds the difference between integral and rule by
```math
 2 T^{j+1}(1/16)^{22}\,2^{21}
             \big(\mathbb E Y_0^{22}+7^{22}\big)/22! .
```
On spatial cells of length $`1/32`$, expand the quadrature sum about the midpoint through degree 18 in position. The error is bounded by $`T^{j+1}(T/64)^{19}/19!`$, since the oscillatory factor has modulus one on the real line. Evaluate each spatial polynomial on 32 closed subcells, with all three errors included. Fourier inversion gives three simultaneous real balls $`P,Q,R`$ for $`\pi f_0,\pi f_0',\pi f_0''`$. On every subcell the verifier checks $`P>0`$ and bounds the log curvature using $`(R-2bQ+b^2P)/P-((Q-bP)/P)^2`$. Here $`b`$ is an integer near the midpoint score, and each numerator is formed at the polynomial level before interval evaluation. This identity holds for every $`b`$ and keeps the cancellation between the terms in the left tail. The verifier bounds the endpoint scores by $`Q/P`$, the left endpoint density by $`P/\pi`$, and sums subcell lower bounds for $`P/\pi`$ to bound the probability.

For the left-tail probabilities at $`x=-13/4`$ and $`x=-21/8`$, the same Gauss nodes bound the integral in
```math
 \mathbb P(Y_0\le x)=\tfrac12-
   \frac1\pi\int_0^\infty \Im\{e^{-itx}\phi(t)\}\,\frac{dt}{t}.
```
This follows by inserting $`e^{-\epsilon t}`$, integrating $`\sin(tz)/t`$ to get $`\arctan(z/\epsilon)`$ and passing to the limit using the integrable Fourier tail and the absence of an atom at $`x`$. The integrand equals $`\mathbb E[(Y_0-x)\int_0^1\cos(rt(Y_0-x))\,dr]`$ at every real $`t`$, including by continuity at zero. Its 22nd derivative is bounded by $`\mathbb E|Y_0-x|^{23}/23`$. The absolute moment here is at most $`2^{22}(1+\mathbb E Y_0^{24}+|x|^{23})`$. The degree-21 Taylor remainder therefore bounds the quadrature error by $`2T(1/16)^{22}2^{22}(1+\mathbb E Y_0^{24}+|x|^{23})/23!`$. The part above $`T`$ is bounded by $`A e^{-cT}/(cT)`$ before division by $`\pi`$. Weak convergence and continuity of the endpoint distribution function preserve the strict probability bound for small positive parameters. [Gil-Pelaez, *Note on the inversion theorem*](https://doi.org/10.1093/biomet/38.3-4.481)

Strict decrease of the score $`f_0'/f_0`$ and its opposite endpoint signs prove the critical-point statement. Positivity of $`f_0`$, strict negativity of the log curvature on this compact interval and uniform convergence through derivative order two carry these inequalities to all sufficiently small positive parameters. The same convergence controls the probability of the fixed interval by integration. The [one-sided score comparison](gaussian-endpoint.md#where-a-subcritical-return-near-zero-would-have-to-occur) combines these bounds with the stationary split equation to localize every possible return near zero to the far left.

Run `python scripts/check_beta_zero_window.py` from the repository root with python-flint 0.9.0. The [verifier](../scripts/check_beta_zero_window.py) regenerates every table directly from the split law.

## A sharper transform bound for any binary split

In the entropy normalization the following estimate holds for every centered binary split law obtained by the tree construction and for the limit at zero. With $`c=(\log 2)^2`$ it reads
```math
 \mathbb E e^{-sY}\le(1+cs)^s\qquad(s\ge0).
```
It gives the coefficient one in the leading $`s\log s`$ growth at the critical endpoint. The [left-tail asymptotic](beta-left-zero.md) shows this leading coefficient is sharp there.

To prove the estimate put $`\Phi(s)=s\log(1+cs)`$ and $`\Delta=\Phi(s)-\Phi(su)-\Phi(sv)`$, with $`v=1-u`$ and $`0<u\le v`$. We show $`sH-\Delta\le\log(1+sH)`$. Integrating $`1/(q(1+csq))`$ from $`p`$ to 1 gives
```math
 \frac{sH-\Delta}{s}=\sum_{p\in\{u,v\}}p\int_p^1
       \frac{dq}{q(1+csq)}=\int_0^1\frac{d\rho(q)}{1+csq}.
```
The sum counts both children also when they are equal. The measure $`\rho`$ has mass $`H`$ and first moment $`2uv`$. Its cumulative mass $`R(q)`$ is zero up to $`u`$, then $`u\log(q/u)`$ up to $`v`$, then $`H+\log q`$ up to 1. Push it forward by $`q\mapsto cq`$ and compare the resulting measure with Lebesgue measure on $`[0,H]`$. The difference $`D`$ of their cumulative masses is either nonpositive or has a single change of sign from negative to positive. In fact $`R(q)/q\le1/e<c`$ for $`u\le q\le v`$, and $`(H+\log q)/q`$ increases for $`v\le q\le1`$ since $`H<1`$. This proves the sign pattern up to the smaller right endpoint. Beyond that point the difference is positive if $`c<H`$ and nonpositive if $`H\le c`$, until both cumulative masses equal $`H`$.

By the first-moment formula,
```math
 \int_0^\infty D(t)\,dt=H^2/2-2cuv\le0
```
using $`H\le2\log(2)\sqrt{uv}`$ proved above. The sign pattern now gives $`\int_0^tD\le0`$ for every $`t`$. Two integrations by parts show that the integral of the convex function $`k(t)=(1+st)^{-1}`$ against the difference of the measures is nonpositive. Indeed it equals $`\int_0^\infty k''(t)\int_0^t D(z)\,dz\,dt`$, with zero boundary terms. Therefore $`sH-\Delta\le s\int_0^H dt/(1+st)=\log(1+sH)`$, as claimed. Endpoint splits follow by continuity.

For $`x\ge1`$, Chernoff's inequality with $`s=(e^{x-1}-1)/c`$ also gives $`\mathbb P(Y\le-x)\le\exp(-(e^{x-1}-1)/c)`$ uniformly over all these split laws. Equivalently, the positive variable $`W=e^{-Y}`$ satisfies $`\mathbb E W^n\le(1+cn)^n`$. Expanding $`e^{tW}`$ and applying the root test with Stirling’s formula gives $`\mathbb E e^{tW}<\infty`$ for $`0\le t<1/(ec)`$, with a uniform upper bound at each such $`t`$.

The split recursion preserves $`e^{\Phi(s)}`$ as an upper bound for the negative transform since its ratio after a split is at most $`e^{-s\mu}\mathbb E(1+sH)\le1`$. Iterate from zero children and pass to the distributional limit by the lower semicontinuity of the exponential moment under weak convergence. Apply the same argument as the parameter tends to zero. For the trial functions $`s\log(1+cs)`$ the constant $`c`$ cannot be decreased in this pointwise comparison. At $`u=v=1/2`$ the order-$`s^2`$ comparison is $`c/2\ge(\log2)^2/2`$.
