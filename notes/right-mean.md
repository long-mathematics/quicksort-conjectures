# A constant-width enclosure for the exponentially tilted right mean

Use the notation of the [right cutoff proof](beta-right-cutoff.md), with the [critical parameter bracket](beta-transition.md). Set $`d=\mu/a`$, $`P=(\Gamma(2a+1)/\Gamma(a+1))^{1/a}`$, $`\lambda(t)=Pe^{dt}/t`$ and $`c=\psi(a+1)`$, where $`\psi`$ denotes the digamma function. For the entropy variable $`Y=\mu X_a`$, let $`K(t)=\log\mathbb E e^{tY}`$.

**Theorem.** For every $`t\ge70`$,
```math
 B(t)-0.001\le K'(t)\le B(t)+1.66,\qquad
 B(t)=\lambda(t)-dt-\log P+c-1-(a-1)/t.
```
In particular the interval has bounded width even as $`K'(t)`$ grows exponentially. For the tilted law at $`T`$, write $`A_T=(Y-K'(T))/\sqrt{\lambda(T)}`$. If $`k>0`$, $`h=k/\sqrt{\lambda(T)}`$ and $`T-h\ge70`$, then
```math
 \mathbb E_T\cosh(kA_T)\le
 \exp(0.0285e^{0.057h}k^2)\,(1+e^{1.661h})/2.
```
Indeed $`B'(t)=(d-1/t)\lambda(t)-d+(a-1)/t^2\le0.057\lambda(t)`$. In integrating the two centered real increments at $`T`$ the positive and negative cases incur respective linear penalties $`(1.661-\theta)h`$ and $`\theta h`$, where $`\theta=K'(T)-B(T)+0.001\in[0,1.661]`$. Convexity bounds the sum of their exponentials by its endpoint value.

## Lower tangent

Let $`w(t)=(a-1+t)\log t+K(t)`$, $`q=w'`$ and $`b(t)=\lambda(t)-\log\lambda(t)+c`$. Recall that $`w''>0`$ on $`[12,\infty)`$. For $`t\ge45`$ write $`n=\lambda(t)>4`$ and let $`X`$ have gamma density $`\phi(x)=x^{a-1}e^{-x}/\Gamma(a)`$. The exact smaller-child density is
```math
 p_t(v)=n^a v^{a-1}e^{v\log v+K(v)+w(t-v)-w(t)}/\Gamma(a),\qquad 0 < v < t/2.
```
Suppose $`q(t)\le b(t)-0.001`$. Use $`w(t-v)-w(t)\ge-v q(t)`$ and $`K(v)\ge0`$. On putting $`x=nv`$, the integral of this density is at least
```math
 \int_0^{nt/2}\phi(x)\left[1+x(\log x-c+0.001)/n\right]dx .
```
The full integral on the positive half-line equals $`1+0.001a/n`$, by differentiation of the gamma integral. On the omitted interval $`x>nt/2\ge90`$, the integrand times $`n`$ is bounded above by $`2x^{14}e^{-x}/\Gamma(a)`$. Its integral from 90 is below $`0.001`$ by the tangent to the log of this majorant. This contradicts normalization. Hence $`q(t)>b(t)-0.001`$ for $`t\ge45`$.

## Upper tangent

Assume $`t\ge70`$ and $`q(t)>b(t)+1.66`$. Put $`T=t+6/\lambda(t)`$ and $`n=\lambda(T)`$. We have $`\lambda(t)>12`$, $`T<10n`$, $`b'(s)\le0.057\lambda(s)`$ throughout $`[T-12,T]`$, and
```math
 b(T)-b(t)\le0.057\cdot6e^{0.057/2}<1.66-1.30.
```
Monotonicity of $`q`$ gives $`q(s)\ge b(s)-0.001+1.30`$ on $`[t,T]`$. On $`[T-12,t]`$ use the lower tangent just proved. The real split-transform upper grid gives $`K(12)<0.24`$, hence $`K(v)\le0.02v`$ for $`0\le v\le12`$. Integrating the lower bounds for $`q`$ from $`T-v`$ to $`T`$ gives an upper bound for $`p_T(v)dv`$ on that interval by $`\phi(x)e^{g(x)/n}dx`$, where $`x=nv`$ and
```math
 g(x)=x(\log x-c+0.021)+0.0285x^2-1.30\min(x,6).
```
Here $`n(T-t)\ge6`$ and the quadratic term comes from $`b(T)-b(T-r)\le0.057nr`$.

For fixed real $`g`$, $`n(e^{g/n}-1)`$ decreases with $`n>0`$ by convexity of the exponential. The [verifier](../scripts/check_right_mean.py) integrates $`12(e^{g/12}-1)\phi`$ on $`[1,144]`$ with interval rectangles of width $`0.01`$, obtaining an upper bound below $`-0.77`$. The integrand on $`(0,1)`$ is negative. For $`144\le x\le12n`$, we have $`g(x)\le x^2`$ and $`g(x)/n\le12(\log x-c+0.021)+0.342x`$. Thus the larger-$`x`$ contribution to $`\int n(e^{g/n}-1)\phi`$ costs at most
```math
 \frac{e^{-12(c-0.021)}}{\Gamma(a)}
 \int_{144}^\infty x^{a+13}e^{-0.658x}\,dx < 3\cdot10^{-8}
```
by the tangent at 144 to the log of the integrand. Finally $`p_T(v)`$ decreases on $`[12,T/2]`$ by convexity of $`w`$. Bounding its mass by $`Tp_T(12)/2`$, and inserting the previous gamma-density bound at $`x=12n`$, gives
```math
 n\int_{12}^{T/2}p_T(v)\,dv\le
 \frac{5\cdot12^{a+11}e^{-12(c-0.021)}}{\Gamma(a)}
 n^{a+14}e^{-(12-0.0285\cdot144)n} < 6.1\cdot10^{-9}.
```
The right side is largest at $`n=12`$. Adding these bounds and using $`\int_0^{12n}\phi\le1`$ would give $`n(\int p_T-1)<-0.77`$. This contradicts normalization and proves the upper bound. Subtracting $`1+\log t+(a-1)/t`$ from the enclosure for $`q`$ gives the theorem.

The [recorded output](../results/right-mean.txt) was produced by `python scripts/check_right_mean.py` with python-flint 0.9.0.

## Position of any contact after Gaussian smoothing

The later [global curvature proof](critical-saddle.md) excludes every positive-variance contact at the critical parameter. The following independent position bound uses the real mean estimate. At the critical parameter, every zero of the log curvature of a Gaussian-smoothed density at a positive position has position strictly below $`3\cdot10^7`$ in the $`48Y`$ scale, for every positive smoothing variance. In entropy units let $`s>0`$ be that variance. A positive position has the unique representation $`K'(t)+st`$ with $`t>0`$. The [centered tilt test](gaussian-tilts.md#a-centered-test-with-variance-between-zero-and-one) implies $`s<K''(t)`$ at a zero, and [far-right inversion](early-right.md) excludes every $`t\ge235`$. It suffices to bound $`48(K'(t)+tK''(t))`$ through 235.

For $`70\le u\le236`$, both $`\lambda'(u)`$ and $`B'(u)`$ are at most $`L\lambda(u)`$ with $`L=0.0518`$, since $`d-1/u<0.05602-1/236<L`$ and $`(a-1)/u^2<d`$. Also $`K'(u)<\lambda(u)`$ by the upper mean estimate. In the cosh bound above, take $`k=2`$ and replace $`0.057`$ by $`L`$ and $`0.0285`$ by $`L/2`$. For $`71\le t\le235`$, $`h=2/\sqrt{\lambda(t)}<1`$ and both increments belong to $`[70,236]`$. The quadratic term of the cosh series gives
```math
 K''(t)\le\lambda(t)V(t),\qquad
 V(t)=\tfrac12\left[e^{2Le^{Lh}}(1+e^{1.661h})/2-1\right].
```
This ratio bound decreases with $`t`$. On a tilt interval $`[l,r]`$ the position is therefore bounded above by $`48\lambda(r)(1+rV(l))`$. The verifier obtains upper bounds $`5.6\cdot10^6`$ on $`[71,170]`$, $`9.6\cdot10^6`$ on $`[170,210]`$, $`1.77\cdot10^7`$ on $`[210,225]`$ and $`2.96\cdot10^7`$ on $`[225,235]`$. For $`0\le t\le71`$, stochastic monotonicity in tilt gives $`\mathbb E_tY^2\le\mathbb E_{71}Y_+^2+\mathbb E_0Y_-^2\le K'(71)^2+K''(71)+2`$ using the [untilted moment bound](beta-right-cutoff.md#consequences-under-gaussian-smoothing). This puts the coordinate below $`675000`$ on the remaining interval. The [left inversion and Gaussian comparison](critical-left-inversion.md) also put every possible positive-variance contact strictly above 72 at the critical parameter.
