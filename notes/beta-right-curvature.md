# The right tail and stability of global log-concavity

**Research note · 8 December 2026.** Proposed proof awaiting independent review. The openness theorem applies at ordinary Quicksort and at median-of-three Quicksort. The widths of these parameter neighborhoods remain unknown.

Let $`U\sim\operatorname{Beta}(a,a)`$, $`H=-U\log U-(1-U)\log(1-U)`$, $`\mu=\mathbb EH`$ and let $`X_a`$ be the [centered path-length limit](https://arxiv.org/pdf/1102.2541#page=6). Use $`Y_a=\mu X_a`$ with density $`g_a`$. Then
```math
 Y_a\stackrel d=U Y_{a,1}+(1-U)Y_{a,2}+\mu-H
```
for independent copies independent of the split. This normalization has a [nondegenerate limit at zero](beta-zero.md). We use $`d_a=\mu/a`$ with $`d_0=\pi^2/6`$.

**Right-tail theorem.** For every finite $`A>0`$,
```math
 -(\log g_a)''(x)\sim\frac{1}{d_a x}\qquad(x\to+\infty)
```
uniformly for $`0<a\le A`$, also at the limiting law $`a=0`$. In the original normalization this gives $`-(\log f_{X_a})''(x)\sim a/x`$ for each fixed $`a>0`$. We also obtain a density equivalent below.

**Global consequence.** There is an $`\epsilon>0`$ such that for every $`|a-1|<\epsilon`$ the log density has strictly negative curvature on the **entire real line**. More generally, the parameters with strictly negative curvature everywhere form an open subset of $`(0,\infty)`$.

Indeed, on any compact positive parameter interval, both the right-tail theorem and the [left-tail theorem](beta-left-curvature.md) give strict signs outside a single compact spatial interval. The latter applies after reflection and a scale change. On the remaining rectangle, the density and its first two derivatives are jointly continuous in parameter and position by the uniform bounds in [the Fourier argument](split-shape.md#analyticity-and-strict-positivity) and weak continuity. The density is positive. Thus strict negativity at one parameter holds in a neighborhood of it by compactness. For $`a=1`$ invoke [Paper 4, Theorem 1](../papers/shape/main.tex), the computer-assisted proof for ordinary Quicksort. For $`a=2`$ apply the same argument to the [global median-of-three theorem](../research/limiting-densities/median-of-three/beta2-global-proof.pdf).

Let $`a_c`$ be the right endpoint of the component of this open set containing 1. Then $`1<a_c\le a_*`$, where $`a_*`$ is the [certified local transition](beta-transition.md). At $`a_c`$ global log-concavity holds by continuity and there is a finite point $`x_c`$ with
```math
 (\log g_{a_c})''(x_c)=(\log g_{a_c})'''(x_c)=0,\qquad
 (\log g_{a_c})^{(4)}(x_c)\le0.
```
Otherwise strict negativity would persist beyond the endpoint. On any compact positive parameter interval **all** such boundary contacts are confined to a bounded set of positions. The [global critical proof](critical-saddle.md) identifies $`a_*`$ as the largest log-concave parameter. Equality $`a_c=a_*`$ remains open because an earlier loss and return have yet to be excluded.

Combining this with the [uniform left estimate at zero](beta-left-zero.md), the spatial compact interval in the $`Y_a`$ scale can be chosen for the **entire** range $`0\le a\le A`$. In particular, any earlier failure below $`a_*`$ must occur on a single compact rectangle, even allowing parameters decreasing to zero. The proofs do not give numerical endpoints for the spatial interval.

The proof adapts the contour in [Paper 4, Sections 3–4](../papers/shape/main.tex). A first-order expansion in the smaller child replaces differentiation of a singular convolution kernel. Keeping the factor $`a`$ in the error terms permits uniform bounds as $`a`$ decreases to zero.

## The real tilt and the smaller child

We use $`Y=\mu X`$ with toll $`\mu-H`$, and write $`\psi(t)=\mathbb E e^{tY}`$ and $`K(t)=\log\psi(t)`$. The estimates in this section are uniform for $`0<a\le A`$ for any fixed finite $`A>0`$. We use the uniform bounds for $`\psi`$ on compact real intervals from the [endpoint argument](beta-zero.md) for parameters through one and the [compact-parameter argument](beta-left-curvature.md#1-real-estimates-and-uniformity) above one. They imply corresponding bounds for all fixed derivatives there by taking a slightly larger interval.

Put
```math
 c_a=\frac{\Gamma(2a)}{\Gamma(a)^2},\quad
 F(t)=t^{a-1+t}\psi(t),\quad w(t)=\log F(t),\quad
 d_a=\frac{\mu}{a},\quad
 \lambda(t)=(2c_a\Gamma(a))^{1/a}\frac{e^{d_a t}}{t},\quad t>0.
```
Both $`d_a`$ and the prefactor in $`\lambda`$ are bounded above and away from zero. In fact, with $`\Psi=\Gamma'/\Gamma`$,
```math
 \mu=\Psi(1+2a)-\Psi(1+a),\qquad
 2c_a\Gamma(a)=\frac{\Gamma(1+2a)}{\Gamma(1+a)}.
```
The first identity follows by differentiating the beta integral. Hence $`d_a\to\Psi'(1)=\pi^2/6`$ and $`(2c_a\Gamma(a))^{1/a}\to e^{\Psi(1)}`$ at zero.
We abbreviate $`\lambda=\lambda(t)`$. The split equation, with $`v=tU`$, gives
```math
 t^a F(t)=c_a e^{\mu t}\int_0^t F(v)F(t-v)\,dv,\qquad
 \frac{\Gamma(a)}{\lambda^a}
 =\int_0^{t/2} F(v)e^{w(t-v)-w(t)}\,dv .
```
Under the tilt $`e^{tY-K(t)}`$, the variable $`v=t\min(U,1-U)`$ has the integrand on the right as its density after normalization. Write $`\mathbb E_t`$ for expectation under this tilt.

**Mean estimate.** We claim
```math
 w'(t)=\lambda+O(t),\qquad K'(t)=\lambda+O(t).
```
Choose a fixed $`R\ge1`$ large enough that $`w`$ is convex on $`[R,\infty)`$ for all these parameters. Indeed
```math
 w''(t)=K''(t)+1/t-(a-1)/t^2,
```
where $`K''\ge0`$. Also $`q=w'(t)\to\infty`$ uniformly because $`K'(t)\ge K'(0)=0`$.

On $`0<v\le R`$,
```math
 F(v)=v^{a-1}\left[1+O\big(v(1+|\log v|)\big)\right]
```
by the bounded real transforms and their derivatives on compact sets. Hence, as $`q\to\infty`$,
```math
 \int_0^R F(v)e^{-qv}\,dv
 =\Gamma(a)q^{-a}\left[1+O\left(\frac{a\log q}{q}\right)\right].
```
Indeed, put $`r=qv`$. The error from the expansion has an extra power of $`v`$, so its relative size is bounded by a constant times
```math
 \frac{1}{q\Gamma(a)}\int_0^\infty
 r^a e^{-r}(1+\log q+|\log r|)\,dr=O(a\log q/q).
```
Here $`1/\Gamma(a)=O(a)`$ and the missing gamma tail beyond $`qR`$ has relative size $`O(a e^{-qR/2})`$. The tangent inequality $`w(t-v)-w(t)\ge-qv`$ on this interval shows that the Laplace integral is at most $`\Gamma(a)\lambda^{-a}`$. Taking logarithms and dividing by $`a`$ gives $`\log(q/\lambda)\ge-O(\log q/q)`$. First this implies $`q\ge c\lambda`$ for a uniform $`c>0`$. Then $`(\log q)/q=O(t/\lambda)`$ and the same comparison gives $`q\ge\lambda-O(t)`$.

We record a consequence of this one-sided estimate. For large $`t`$ and $`0\le v\le R`$ it gives
```math
 w(t-v)-w(t)\le-c_1\lambda v
```
for some $`c_1>0`$, since $`\lambda(s)\asymp\lambda(t)`$ on $`[t-R,t]`$. For $`R\le v\le t/2`$, convexity makes $`w(v)+w(t-v)`$ nonincreasing in $`v`$. Thus the integrand in the split identity there is at most $`F(R)e^{-c_1\lambda R}`$. In particular for any fixed $`j>0`$ and sufficiently small fixed $`\eta>0`$,
```math
 \mathbb E_t\left[v^j\exp\{\eta\lambda\min(v,1)\}\right]=O_j(a\lambda^{-j}).
```
On $`[0,R]`$ integrate $`O(v^{a+j-1}e^{-(c_1-\eta)\lambda v})`$ before normalization, then use $`\Gamma(a+j)/\Gamma(a)=O_j(a)`$. Beyond $`R`$ the exponential bound absorbs all fixed powers of $`t`$ and $`\lambda`$, retaining the factor $`1/\Gamma(a)=O(a)`$.

For the reverse inequality on $`q`$ apply the split identity at $`T=t+h`$ with $`h=B t/\lambda`$ and $`B`$ a sufficiently large fixed constant. Then $`\lambda(T)=\lambda+O(t)`$. By the preceding exponential estimate at $`T`$ with $`j=1`$, the fraction of the integral with $`v>h`$ is at most
```math
 \frac{\mathbb E_T[v e^{\eta\lambda(T)\min(v,1)}]}{h e^{\eta\lambda(T)h}}
 = O\left(\frac{a e^{-\eta\lambda(T)h}}{\lambda(T)h}\right)
 = O(a\lambda^{-2})
```
by the choice of $`B`$. For $`0\le v\le h`$, convexity gives $`w(T-v)-w(T)\le-qv`$ since $`T-v\ge t`$. Thus
```math
 \frac{\Gamma(a)}{\lambda(T)^a}\left(1-O(a\lambda^{-2})\right)
 \le \int_0^R F(v)e^{-qv}\,dv
 =\Gamma(a)q^{-a}(1+O(at/\lambda)).
```
Taking logarithms and dividing by $`a`$ gives $`q\le\lambda+O(t)`$, proving the claim since $`w'(t)-K'(t)=1+\log t+(a-1)/t`$. Integrating gives
```math
 K(t)=\frac{\lambda(t)}{d_a}(1+O(1/t)).
```
Indeed $`\lambda'(t)=\lambda(t)(d_a-1/t)`$, and the integral of $`\lambda(s)/s`$ from a fixed positive point to $`t`$ is $`O(\lambda(t)/t)`$ by splitting at $`t/2`$.

**Smaller-child moments.** For every fixed $`j>0`$,
```math
 \mathbb E_t v^j=
 \frac{\Gamma(a+j)}{\Gamma(a)}\lambda^{-j}(1+O(t/\lambda)).
```
In fact, on $`0\le v\le R`$ the mean estimate and $`|\lambda'(s)|=O(\lambda(t))`$ on $`[t-R,t]`$ give
```math
 w(t-v)-w(t)=-\lambda v+O(\lambda v^2+tv).
```
Both this exponent and $`-\lambda v`$ are at most $`-c_2\lambda v`$ for some $`c_2>0`$. Their exponentials therefore differ by $`O(e^{-c_2\lambda v}(\lambda v^2+tv))`$. Integrating against $`v^j F(v)`$ and using the expansion of $`F(v)`$ gives the asserted error. The relevant shape parameter in the gamma integrals is now $`a+j`$, bounded away from zero. The part beyond $`R`$ is exponentially small in $`\lambda`$ before normalization. In particular $`\mathbb E_t v\sim a/\lambda`$ and $`\mathbb E_t v^2=O(a\lambda^{-2})`$.

**Gaussian limit under real tilting.** Set $`Z_t=(Y-K'(t))/\sqrt\lambda`$. For every bounded real $`h`$,
```math
 \log\mathbb E_t e^{hZ_t}
 = K(t+h/\sqrt\lambda)-K(t)-\frac{h}{\sqrt\lambda}K'(t)
 =\frac{d_a h^2}{2}+O\left(\frac{1}{t}+\frac{t}{\sqrt\lambda}\right).
```
Indeed integrate $`K'(t+r)-K'(t)=\lambda'(t)r+O(\lambda r^2+t)`$ up to $`h/\sqrt\lambda`$, using $`\lambda'(t)/\lambda=d_a-1/t`$. The error is uniform on every compact $`h`$-interval. This proves a centered normal limit of variance $`d_a`$ with convergence of all fixed moments. More precisely, along any sequence $`t\to\infty`$ and $`a\to a_0\in[0,A]`$, the limit has variance $`d_{a_0}`$ with $`d_0=\pi^2/6`$. Bounds at both signs of each larger fixed $`h`$ give tightness and uniform integrability for smaller exponential weights and for every fixed power, and the limiting moment generating function determines the law. In particular
```math
 K''(t)=\lambda(d_a+o(1)),\qquad
 \mathbb E_t|Y-K'(t)|^j=O_j(\lambda^{j/2})\quad(j\ge0\ \text{fixed}).
```

## A contour identity with two frequency ranges

Write $`P(z)=z^{a-1+z}`$, using the principal logarithm, so $`F(z)=P(z)\psi(z)`$. For $`z=t+iy`$, $`t>0`$, $`y\ge0`$ put
```math
 C(t,y)=\frac{\psi(t+iy)}{\psi(t)},\quad
 \rho=e^{i\mu y}(t/z)^a,\quad
 R_z(v)=\frac{P(z-v)P(t)}{P(z)P(t-v)}.
```
The convolution identity holds for $`z`$ by the same change of variable on the straight segment. Deform the path through $`t/2`$ and $`t/2+iy`$. The endpoint singularities are integrable since $`a>0`$, as is seen by cutting off circles of radius tending to zero at each end. The two horizontal pieces are equal after reversal and substitution. Hence
```math
 C(t,y)=\rho\,\mathbb E_t[R_z(v)C(t-v,y)]+\mathcal V(t,y),
 \qquad
 \mathcal V=\frac{c_a e^{\mu z}}{z^a P(z)\psi(t)}
 \int_{t/2}^{t/2+iy}F(u)F(z-u)\,du .
```

For $`v\le t/2`$ we have
```math
 |R_z(v)|\le e^{C_1 v/t},\qquad
 |R_z(v)-1|\le C_2 vy/t\quad(0\le y\le1,\ t\ge2).
```
For the first inequality integrate the real part of the logarithmic derivative $`1+\log z+(a-1)/z`$ along horizontal segments. The logarithm contributes a nonpositive term to $`\log |R_z|`$ and the rational term costs at most $`2|a-1|v/t`$. For the second integrate the derivative of $`\log R_z`$ in $`y`$, using the bound $`O(1/t)`$ for the second derivative of $`\log P`$ on these segments.

Here are two bounds on the vertical integral. For sufficiently large $`t`$ and $`0\le y\le1`$,
```math
 |\mathcal V(t,y)|\le C_3 a e^{-c\lambda}.
```
For the second bound fix $`N\ge1`$ and suppose at $`s=t/2`$ we have
```math
 |C(s,r)|\le D(1+\sqrt{\lambda(s)}\,r)^{-N}
 \quad\text{for all }r\ge0,\qquad D\ge1.
```
Then, putting $`b=y/t`$, $`q=\sqrt\lambda\, y`$, for all $`y\ge0`$ we have
```math
 |\mathcal V(t,y)|\le C_N D(1+q)^{-N} e^{-c\lambda}
 \min\{1,a\log(1+b)\}.
 \tag{1}
```
Throughout, positive constants may change and depend on $`A`$ and on fixed orders.

In fact $`r\mapsto\Re[(s+ir)\log(s+ir)]`$ is concave, so the ratio of the exponential powers in the integrand to the corresponding power at $`z`$ is at most $`2^{-t}`$ in modulus, with maximum at $`r=y/2`$. Since $`\mu\le\log 2`$ this absorbs $`e^{\mu t}`$. Further $`2K(t/2)-K(t)\le-c\lambda`$ by the real estimates. The remaining algebraic factors after $`r=tu`$ are bounded, up to a constant and $`c_a=O(a)`$, by the integral
```math
 (1+b)^{1-2a}\int_0^b(1+u)^{a-1}(1+b-u)^{a-1}\,du
 \le C_4\,\frac{1-(1+b)^{-a}}{a}.
```
Indeed use symmetry and compare $`1+b-u`$ with $`1+b`$ on the first half. Multiplying by $`c_a`$ yields the minimum in (1). For the first vertical bound use $`|C|\le1`$ on both factors. For (1) apply the assumed bound to just the factor of larger frequency, at least $`y/2`$. The cost of replacing $`\lambda(t/2)`$ by $`\lambda(t)`$ is at most $`e^{O_N(t)}`$ and is absorbed by the exponential in $`\lambda`$. This argument uses $`D`$ only once.

## Central frequencies

For fixed $`y`$, differentiating the real tilt yields
```math
 |\partial_t^2 C(t,y)|\le 2K''(t).
```
Indeed the reweighting factor for this derivative is $`(Y-K'(t))^2-K''(t)`$. On the whole interval $`[t/2,t]`$ the right side is $`O(\lambda(t))`$ by the real Gaussian estimate. For $`0\le y\le1`$ expand $`C(t-v,y)`$ at $`t`$ in the contour identity. Replacing $`R_z`$ by 1 first costs $`O(\mathbb E_t v/t)`$. The Taylor remainder costs $`O(\lambda\mathbb E_t v^2)=O(a/\lambda)`$. Thus, with $`m=\mathbb E_t v\sim a/\lambda`$,
```math
 \partial_t C(t,y)=\frac{1-\rho^{-1}}{m}C(t,y)+O(1).
```
Here $`|\rho|`$ is bounded away from zero. Put $`G=e^{-iyK'(t)}C(t,y)`$. Direct differentiation gives $`\partial_y G=i e^{-iyK'(t)}\partial_t C`$. The real part of $`i(1-\rho^{-1})`$ is
```math
 -(1+y^2/t^2)^{a/2}\sin(\mu y-a\arctan(y/t))\le -c a y .
```
Indeed $`\mu/a=d_a`$ is bounded away from zero, and the angle lies between $`a y(d_a-1/t)`$ and $`\log 2`$. Variation of constants now gives
```math
 |C(t,y)|\le e^{-c\lambda y^2}
   + C_5\int_0^y e^{-c\lambda(y^2-r^2)}\,dr
 \le e^{-c q^2}+ C_6/\sqrt\lambda.
```
In particular for $`q\le t^2`$ this implies $`|C(t,y)|\le D_N(1+q)^{-N}`$ for every fixed $`N`$ and all large $`t`$, since $`t^2/\sqrt\lambda\to0`$ exponentially.

## All remaining frequencies

We prove for every fixed $`N`$ and all sufficiently large $`t`$ that
```math
 |C(t,y)|\le D(1+\sqrt{\lambda(t)}\,y)^{-N}\qquad (y\ge0).
 \tag{2}
```
Choose $`T`$ large enough for the estimates below, independently of $`D`$. Choose $`D\ge1`$ so that (2) holds strictly on $`[T/2,T]`$ by [uniform Fourier decay for bounded tilts](beta-zero.md), and strictly throughout the central range above. For each fixed positive parameter, if there is a violation at some later tilt, take a first contact on a bounded tilt interval. Such a contact exists by continuity and uniform exponential decay on each compact tilt interval, which prevents escape in $`y`$.

At contact $`q>t^2`$. Dividing the horizontal bound by $`D(1+q)^{-N}`$ gives at most
```math
 (1+b^2)^{-a/2}\mathbb E_t e^{C_N v}
 \le (1+b^2)^{-a/2}(1+O_N(a/\lambda)).
```
Use $`\lambda(t)/\lambda(t-v)\le e^{d_a v}`$ and the real exponential estimate with $`j=1`$, since $`C_N v\le\eta\lambda\min(v,1)`$ for large $`t`$ and $`v\le t/2`$. The saving from the prefactor is
```math
 1-(1+b^2)^{-a/2}\ge c\min\{1,a\log(1+b^2)\}.
```
For $`b\le1`$ this dominates $`c' a b^2`$ and $`b^2>t^2/\lambda`$. For $`b\ge1`$ it dominates both $`c'a`$ and $`c'\min\{1,a\log(1+b)\}`$. In either case it strictly exceeds the sum of the horizontal error and the normalized vertical bound (1) for sufficiently large $`T`$. This rules out contact and proves (2).

## Inversion

Under the real tilt let $`p_t`$ be the density of $`(Y-K'(t))/\sqrt\lambda`$. The real Gaussian limit and (2) imply by Fourier inversion, for each fixed $`j`$,
```math
 \sup_z|p_t^{(j)}(z)-\varphi_{d_a}^{(j)}(z)|\longrightarrow0 ,
```
where $`\varphi_d`$ denotes the centered normal density of variance $`d`$. Use $`N>j+1`$ and take subsequences on which $`a`$ converges, allowing zero. At $`x=K'(t)`$ undoing the tilt gives
```math
 g_a(x)\sim \frac{\exp(K(t)-tx)}{\sqrt{2\pi d_a\lambda(t)}},
 \qquad
 -(\log g_a)''(x)=-\lambda^{-1}(\log p_t)''(0)
 \sim\frac{1}{d_a x}.
```
Here $`x/\lambda\to1`$. The map $`K'`$ increases strictly from zero to infinity on the positive half-line and is bounded uniformly on compact tilt intervals, so this covers all large $`x`$ uniformly. Passing to the limit at each fixed large $`x`$ by the convergence of densities and derivatives in the [endpoint argument](beta-zero.md) gives the curvature conclusion at zero as well.
