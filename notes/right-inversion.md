# Tilted Fourier inversion on the far right at the critical parameter

**Research note · 8 December 2026.** Computer-assisted proof awaiting independent review. Write $`Y=\mu_a X_a`$, $`K(t)=\log\mathbb E e^{tY}`$, and use the full [critical bracket](beta-transition.md), $`|a-12.0094953987258|\le10^{-13}`$. In the scale $`48Y`$ the log curvature is strictly negative throughout $`[9\cdot10^7,\infty)`$. More precisely, for entropy units $`Y`$ and Gaussian smoothing variance $`s\ge0`$, the log curvature is strictly negative at every $`K'(t)+st`$ with $`t\ge308`$.

We use the definitions and numbering (1)–(5) of the [right cutoff proof](beta-right-cutoff.md), writing $`C(t,y)=\mathbb E_t e^{iyY}`$, $`q=\sqrt{\lambda(t)}y`$ and $`g_t(q)=e^{-iyK'(t)}C(t,y)`$. The calculations below use the real exponentially tilted distribution. The eighth moment of that law permits us to bound the second derivative of $`g_t`$ from its values at nearby frequencies. This yields a polynomial envelope and an integrated error bound for inversion.

## Real and complex estimates used in the continuation

Put $`b(t)=18.18e^{0.056t}/t`$, $`u(t)=18.19e^{0.05602t}/t`$ and $`D(v)=12\log v+16`$. The gamma and digamma expressions in the right cutoff proof give $`b(t)<\lambda(t)<u(t)`$. The mean estimate $`|K'-\lambda|\le D(\lambda)`$ holds from 229 onward by the [extension of (1)](beta-right-cutoff.md#consequences-under-gaussian-smoothing). All of (1), including its smaller-child moment bounds, holds for $`t\ge278`$ on this narrower parameter range. Here are the substitutions in the proof of (1). We have $`\lambda>370000`$, $`t<\sqrt\lambda`$, $`h=200\log\lambda/\lambda<0.007`$. The upper estimates with rates $`0.49\lambda`$ and $`0.48\lambda`$ and the tail bound beyond $`h`$ still apply, since the required lower estimate on $`w'`$ starts at 250. The later bound with rate $`0.999\lambda`$ follows from $`(12.4\log\lambda+24)/\lambda<0.001`$. The gamma integral lower estimate for the mean uses $`(13\log\lambda+16)/\lambda<0.001`$. These give the same $`11,13,165`$ constants for $`\lambda\mathbb E_t v`$, $`\lambda^2\mathbb E_t v^2`$ and the same exponential moment through rate 8. In the contour bound (3), the comparison of $`K'(t-1)`$ with $`K'(t-30)`$ uses the mean estimate through 229 and
```math
 e^{-0.057}-e^{-1.65}278/248-2D(b(278))/b(278)>0.6.
```
The bounds $`|R_z|\le1`$, $`|R_z-1|\le3yv/t`$ continue to hold since $`\Re z-v\ge139`$.

For $`T\ge297`$ the same mean estimate gives a bound on centered real increments $`|v|\le4/\sqrt{\lambda(T)}`$,
```math
 K(T+v)-K(T)-vK'(T)\le0.029\lambda(T)v^2+2.1 D(\lambda(T))|v|.
```
Indeed $`|\lambda'(T+r)|\le0.058\lambda(T)`$ and $`D(\lambda(T+r))<1.1D(\lambda(T))`$ on these intervals. For $`A_T=(Y-K'(T))/\sqrt{\lambda(T)}`$ under this tilt set
```math
 d_m(T)=\frac{m!}{k^m}
 \left[\exp\left(0.029 k^2+2.1 k D(b(T))/\sqrt{b(T)}\right)-1\right],
 \qquad (m,k)=(2,3),(8,4).
```
Taking the average of the two moment generating functions at $`\pm k`$ bounds $`\mathbb E_T A_T^m`$ by $`d_m(T)`$, decreasing in $`T`$. In particular $`d_2(297)<0.68`$ and $`d_8(297)<4`$.

For $`t\ge298`$, $`0\le q\le5t`$ the centered contour equation is
```math
 g_t'=\mathcal A g_t+E,\qquad
 \Re\mathcal A\le-0.04q,\quad
 |\mathcal A+\beta q|\le q^2/(11\sqrt\lambda),\quad .04<\beta<.062.
 \tag{1}
```
Indeed $`0\le y\le1.44`$ here and $`\sin(\mu y-a\arctan(y/t))\ge0.52y`$, using the decrease of $`\sin x/x`$ on this range and $`\mu-a/t\ge0.67-a/298`$. The second order expansion of $`e^{-i\mu y}(1+iy/t)^a`$ through its linear term still uses a second derivative bounded by 2 directly from its first two logarithmic derivatives. As in (4) of the right cutoff proof, $`E`$ is the sum of the following bounds in modulus, with $`m=\mathbb E_t v`$ and $`T\in[t-h,t]`$:
```math
 \frac{1}{m\sqrt\lambda}
 \left(\frac{\mathbb E_t v^2}{2}\sup_T|\partial_T^2 C(T,y)|
 +\frac{3y m}{t}\sup_T|C(T,y)|\right)+\lambda^{-19}.
 \tag{2}
```
The last term covers the vertical integral divided by $`|\rho|m\sqrt\lambda`$ and the large-child-displacement Taylor error. For $`v>h`$ the error before division by $`m\sqrt\lambda`$ is bounded by the integral of $`4+v\sqrt{0.68\lambda}`$ on this tail, whose exponential moments of orders zero through two are below $`\lambda^{-30}`$ as above. The vertical bound has an exponentially small factor $`e^{-0.6\lambda}`$, with $`|\rho^{-1}|=(1+y^2/t^2)^{a/2}<2`$. In particular for any $`t_0\le t-h`$, $`t_0\ge297`$, the estimate $`|\partial_T^2 C|\le2d_2(t_0)\lambda`$ gives
```math
 |E|\le E_0/\sqrt\lambda,\qquad E_0=15 d_2(t_0)+0.03,\qquad
 |g_t(q)|\le e^{-0.02q^2}+\frac{50 E_0}{q\sqrt\lambda}.
 \tag{3}
```
The last inequality follows by integrating (1) and $`q^2-r^2\ge q(q-r)`$ for $`0\le r\le q`$.

## A common polynomial envelope

For $`t\ge139`$ we claim
```math
 q^4 |g_t(q)| < B(t)=16000+\exp(192-7.8(t-278)) .
 \tag{4}
```
For $`139\le t\le278`$ use the [three-lines argument](beta-right-cutoff.md#all-higher-frequencies) on the strip with real endpoints 0 and 279. The untilted estimate $`2e^{-0.0001|y|}`$ and $`K(279)\le279(u(279)+D(u(279)))<2\cdot10^8`$ give $`|C(t,y)|\le \exp(2\cdot10^8+279^2+1-y/2790000)`$ for $`y\ge0`$. Using modulus at most one up to $`10^{16}`$ and this bound beyond proves $`q^4|g_t(q)|<e^{192}`$. The same argument on larger finite strips gives uniform decay faster than any power on every compact tilt interval.

At a first contact with (4) for $`t>278`$, if $`q>5t`$, the horizontal contour term after multiplying by $`q^4/B(t)`$ is at most
```math
 (1+y^2/t^2)^{-a/2}\mathbb E_t e^{(7.8+0.114)v}
 \le (1+104/\lambda)/(1+150/\lambda)<1-40/\lambda .
```
Use the previous tilts, $`B(t-v)/B(t)\le e^{7.8v}`$ and $`\lambda(t)/\lambda(t-v)\le e^{0.057v}`$. The corresponding vertical term is at most $`2\cdot10^7 e^{-0.6\lambda}16e^{(7.8+0.114)t/2}<1/\lambda`$, by the bound at $`t/2`$ and frequency at least $`y/2`$. These exclude contact. For $`q\le5t`$ and $`t\le298`$, $`(5\cdot298)^4<B(298)`$ suffices. For $`q\le24`$ and $`t\ge298`$ use (3) and $`\max q^4 e^{-0.02q^2}=100^2e^{-2}`$.

Suppose $`24\le q\le5t`$ remains. For $`T\in[t-h,t]`$ put $`q'=\sqrt{\lambda(T)}y`$. Throughout $`|x-q'|\le4.5`$, (4) up to this first tilt gives
```math
 |g_T(x)|\le\delta=\min(1,3B(t)/q^4).
```
Indeed $`q'\ge0.999q`$ and $`B(T)\le e^{7.8h}B(t)`$. The bound at $`T=t`$ follows by continuity at first contact and holds at all frequencies. The symmetric difference for the second derivative through degree seven uses the weights $`-49/18,\,3/2,\,-3/20,\,1/90`$ at distances $`0,1,2,3`$, with both signs at positive distances. Their total absolute value is below $`6.045`$. With step $`j=1.5\delta^{1/8}`$, Taylor expansion with eighth derivative bounded by $`d_8(T)`$ gives
```math
 |g_T''(q')|\le 6.045\delta/j^2+0.0056\,d_8(T) j^6
 =\big(6.045/1.5^2+0.0056\cdot1.5^6 d_8(T)\big)\delta^{3/4}.
 \tag{5}
```
The error coefficient bounds the absolute weights times the eighth powers of the node distances divided by $`8!`$. The coefficient in parentheses is below 3. Since $`\partial_T^2 C(T,y)`$ equals $`-\lambda(T)e^{iyK'(T)}g_T''(q')-K''(T)C(T,y)`$, (2) gives
```math
 |E|\le \frac{64B(t)^{3/4}}{\sqrt\lambda\, q^3}
        +\frac{9 B(t)}{\lambda t q^3}.
 \tag{6}
```
Here the tail term $`\lambda^{-19}`$ is absorbed by the strict slack between $`7.5(3+0.68)`$ and 28 in the coefficient of $`\delta^{3/4}/\sqrt\lambda`$, using $`\delta\ge\min(1,3B/(5t)^4)`$, $`t<\sqrt\lambda`$. At a contact in this region $`(|g_t|)'=-4|g_t|/q`$ because $`q^4|g_t(q)|`$ attains a maximum. But (6) divided by $`B(t)/q^3`$ is less than $`0.04-4/24^2`$. Equation (1) gives a strictly smaller derivative. This proves (4).

## An integrated estimate at the saddle

Take $`t\ge308`$ and $`Q=5t`$. For $`0\le q\le Q`$, estimate the perturbation of the comparison Gaussian $`g_G(q)=e^{-\beta q^2/2}`$ using (1). When estimates (3) and (5) are both used, for $`T\in[t-h,t]`$ set $`b=b(307)`$, $`v_2=d_2(307)`$, $`m_8=d_8(307)`$, $`E_0=15v_2+0.03`$ and
```math
 x=\max(0.001,\,0.999q-4.5),\qquad
 \delta=\min\left(1,\frac{1.06\cdot16001}{x^4},
                 e^{-0.02x^2}+\frac{50E_0}{\sqrt b\,x}\right).
```
Now (4) gives the polynomial bound for $`g_T`$ in the stencil around $`q'`$. For the bound from (3) on that stencil one needs its conclusion up to $`q'+4.5`$ at tilt $`T`$. The proof of (1) and (3) for $`T\ge307`$ only requires frequency divided by $`\sqrt{\lambda(T)}`$ below $`1.44`$. Here $`y+4.5/\sqrt{\lambda(T)}\le5t/\sqrt{\lambda(t)}+4.5/\sqrt{b(307)}<1.44`$. Thus the same integration gives (3) throughout the stencil with the stated $`E_0`$, as the Taylor estimates refer only to tilts above 307. If the lower end of the stencil is below $`0.001`$ the minimum is one. Formula (2) with (5) now gives
```math
 |E|\le\frac1{\sqrt b}\left[
 \min\big(E_0,\,7.5((6.045/1.5^2+0.0056\,1.5^6m_8)\delta^{3/4}+v_2\delta)\big)
 +\frac{3q\delta}{307\sqrt b}\right]+\lambda^{-19}.
 \tag{7}
```
Taking the variation of constants with $`\mathcal A`$ acting on $`g_t-g_G`$ adds the forcing $`|\mathcal A+\beta q| g_G\le q^2e^{-0.02q^2}/(11\sqrt b)`$. After multiplying by the inversion weight $`q^2`$ and integrating over $`[0,Q]`$, any forcing at frequency $`r`$ costs at most
```math
 \Gamma(r)=\int_r^\infty q^2e^{-0.02(q^2-r^2)}\,dq
 \le25r+\min(157,625/r).
```
Integration by parts and the Gaussian integral give this bound, with the second term 157 at zero. The contribution of the $`\lambda^{-19}`$ term is below $`0.001`$ by $`t<\sqrt\lambda`$.

The [scalar verifier](../scripts/check_right_inversion.py) bounds this integral using (7) and the additional Gaussian forcing, first on $`[0,512]`$ in intervals of length $`1/32`$. The right endpoint bounds increasing factors and the left endpoint bounds decreasing ones. Beyond 512, $`x>0.99r`$ so $`\delta\le Z/r^4`$ with $`Z=1.06\cdot16001/0.99^4`$. Then the forcing excluding $`\lambda^{-19}`$ has an explicit constant times $`r^{-3}`$ as an upper bound, and $`\Gamma(r)<26r`$. The code evaluates the resulting convergent integral. Finally the contribution of $`|g_t|`$ above $`Q`$ costs at most $`16001/Q`$ by (4). These losses total less than 71, whereas $`\int_0^{20}q^2e^{-0.031q^2}dq>80`$. Thus $`\Re\int_0^\infty q^2g_t(q)dq>0`$, giving a strictly negative second derivative of the centered tilted density at zero. Undoing the tilt gives strictly negative log curvature at $`K'(t)`$. By the mean estimate $`48K'(308)\le48(u(308)+D(u(308)))<9\cdot10^7`$, proving the spatial conclusion.

In fact the cumulative integral $`\Re\int_0^v q^2g_t(q)dq`$ is positive for every $`v>0`$. Above 20 the preceding proof used absolute costs. Through frequency 8 the unweighted comparison error is bounded by $`(E_0q+q^3/33)/\sqrt b`$ directly from (1) and (3), smaller than $`e^{-0.031q^2}`$. Between 8 and 20 the comparison integral already exceeds 34 at 8 and the full cost on $`[0,20]`$ is below 34. Thus integration by parts against $`e^{-s q^2/(2\lambda)}`$ preserves positivity, as in the [Gaussian version of tilted inversion](beta-right-cutoff.md#consequences-under-gaussian-smoothing).
