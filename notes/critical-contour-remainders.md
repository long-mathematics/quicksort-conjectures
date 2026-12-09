# Remainders in the deformed right contour

Let $`a`$ belong to the [critical parameter bracket](beta-transition.md). Write $`M(z)=\mathbb E e^{zY}`$ in entropy units, $`K=\log M`$ on the real axis, $`n=\lambda(t)=P e^{dt}/t`$, $`d=\mu_a/a`$ and $`c=\psi(a+1)`$, where $`\psi`$ is the digamma function. The constants $`P`$ and $`d`$ are those of the [right mean enclosure](right-mean.md). In this note $`86\le t\le235`$, $`z=t+iy`$ and $`|y|\le8`$. The [scalar verifier](../scripts/check_critical_contour_remainders.py) gives the bounds below using outward-rounded arithmetic. See its [transcript](../results/critical-contour-remainders.txt).

## Horizontal truncation for the true transform

Let $`p_t(v)`$ be the tilted smaller-child density on $`0<v<t/2`$ and $`x=nv`$. Put $`\phi_a(x)=x^{a-1}e^{-x}/\Gamma(a)`$. On $`v\le12`$ the [gamma comparison](right-mean.md#upper-tangent) without its extra conditional improvement gives
```math
 p_t(v)\,dv\le\phi_a(x)\exp\big((x(\log x-c+0.021)+0.0285x^2)/n\big)\,dx.
```
Indeed, integrate the lower mean tangent on $`[t-v,t]`$ and use $`K(v)\le0.02v`$. Here $`t-v\ge74`$. Write $`n_0=\lambda(86)>26.15`$, $`n_1=\lambda(235)<40357`$ for each parameter. On $`160\le x\le200`$ we may replace the exponential $`e^{-x}`$ and its correction by $`e^{-r_1 x}`$, with
```math
 r_1=1-(\log200-c+0.021+0.0285\cdot200)/n_0 .
```
On $`200\le x\le12n`$ use $`r_2=0.658-(\log(12n_0)-c+0.021)/n_0`$, since the logarithmic quotient decreases. The verifier uses the certified uniform lower and upper bounds on $`n_0,n_1`$ in these comparisons. For $`j=1,2`$ bound the respective integral by the tail from its left endpoint $`b_j`$ using the tangent to $`(a-1)\log x-r_j x`$. The result is $`b_j^{a-1}e^{-r_j b_j}/(\Gamma(a)(r_j-(a-1)/b_j))`$.

For $`v\ge12`$ the density is decreasing by convexity of $`w(v)=(a-1+v)\log v+K(v)`$ on $`[12,\infty)`$ and symmetry of $`w(v)+w(t-v)`$. Use $`tp_t(12)/2`$ and the rate $`r_2`$ at $`x=12n`$. Its upper bound after replacing $`t`$ by 235 decreases for $`n\ge n_0`$ since $`a/n_0<12r_2`$. These three contributions times $`n_1`$ total less than $`1.882\cdot10^{-24}`$. This also bounds $`n`$ times the omitted horizontal term of the [normalized contour](beta-right-cutoff.md#centered-fourier-estimates), since $`|\rho R_z(v)|\le1`$ for $`t-v\ge t/2\ge43>2(a-1)`$.

For the converse mean estimate on the retained interval, convexity of $`w`$ and its upper derivative bound yield a lower density $`\phi_a(x)\exp(x(\log x-c-1.66)/n)`$. Use $`x(\log x-c-1.66)\ge-\exp(c+0.66)`$ and $`\int_0^{160} x\phi_a(x)\,dx>11.99`$, the latter by the same tail tangent. Consequently $`n\mathbb E_t[v\mathbf1_{\{nv\le160\}}]>4`$.

## Vertical part for the true transform

The [vertical contour estimate](beta-right-cutoff.md#centered-fourier-estimates) bounds its normalized modulus by $`2\cdot10^7 \exp(2K(t/2)-K(t))`$. Here the exponential powers give $`e^{-(\log2-\mu_a)t}\le1`$, the algebraic integral is at most one and both normalized child transforms have modulus at most one. The difference $`K(t)-2K(t/2)`$ increases by convexity. The [real grids](tilted-fourier-tail.md#positive-real-transform-bounds) give $`K(86)-2K(43)>273.1133`$. Multiplication by $`n_1`$ gives a bound below $`1.974\cdot10^{-107}`$ for the scaled vertical term.

## Closing segment for the model

The real integration endpoint $`v=160/n`$ maps to $`x=160\lambda(z)/n`$. Join it to $`x=160`$ by a straight segment. As $`\lambda(z)/n=(t/z)e^{idy}`$ and $`d>1/t`$, the whole segment has $`|\arg x|<0.45`$ and $`143.452<\Re x\le |x|\le160`$. Its length is at most 320. Also $`v=x/\lambda(z)`$ satisfies $`\Re v>0`$ and $`|v|<6.2`$. The transformed model integrand, excluding $`x^{a-1}M(v)/\Gamma(a)`$, equals $`\exp(-x+xD(v)+v(\log x+H(v)))`$ with the functions of the [residual calculation](critical-saddle-residual.md). In $`D`$ average $`1-e^{-d u v}/(1-uv/z)`$ over $`0\le u\le1`$. Since $`|1-e^{-d u v}|\le d u|v|`$, this gives $`|xD(v)|<36.160`$.

For $`H`$ first separate $`-c-(a+1)d/2`$. The [model polynomial](../scripts/critical_saddle_model.py) evaluated at $`(2(z-uv)-317)/171`$ has modulus below $`0.09874`$. Indeed $`|\Re((2(z-uv)-317)/171)|\le1`$ and the absolute imaginary part is at most $`2(8+6.2)/171`$. This rectangle is inside the Bernstein ellipse of parameter 2, where $`|T_j|\le(2^j+2^{-j})/2`$. Summing the absolute coefficients with these weights proves the claim. The integral expression for the remaining terms therefore gives
```math
 \begin{split}
 |\log x+H(v)| \le{}&
 \sqrt{(\log160-c-(a+1)d/2)^2+0.45^2}\\  &+d(6.2)/2-\log(1-6.2/86)
 +(a+1)/(2(86-6.2))+0.09874 .
 \end{split}
```
Here $`\log(\Re x)>c+(a+1)d/2`$ and $`|\log(1-uv/z)|\le-\log(1-|v|/86)`$. The resulting product bound is $`|v(\log x+H(v))|<16.484`$. Finally $`|M(v)|\le M(\Re v)\le e^{0.02(6.2)}`$. Substituting these estimates and multiplying by $`n_1`$ bounds the scaled closing-segment contribution by $`2.411\cdot10^{-16}`$.
