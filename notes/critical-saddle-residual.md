# Continuing the tilted transform across the finite right interval

**Research note.** Write $`M(z)=\mathbb E e^{zY}`$ for the centered entropy variable $`Y=\mu_a X_a`$ with $`|a-12.0094953987258|\le10^{-13}`$. The [candidate](../scripts/critical_saddle_model.py) is $`\widehat M(z)=\exp(J(z)+b)`$ with the real constant $`b`$ fixed by $`\widehat M(83)=M(83)`$. We prove
```math
 \frac{|M(t+iy)-\widehat M(t+iy)|}{\widehat M(t)}<2.38\cdot10^{-8}
 \quad(86\le t\le235,\quad |y|\le8).
```
This supplies the low-frequency transform enclosure in [tilted Fourier inversion at the critical value](critical-saddle.md). The argument uses the [initial complex transform comparison](../scripts/check_critical_saddle.py) and the [contour remainders](critical-contour-remainders.md).

## A holomorphic defect

Set $`P_0(z)=z^{a-1+z}`$ using the principal logarithm, $`F=P_0 M`$, and $`w=(a-1+z)\log z+J(z)+b`$. Use $`d=\mu_a/a`$, $`c=\psi(a+1)`$ and $`n(z)=P e^{dz}/z`$, where $`P^a=\Gamma(2a+1)/\Gamma(a+1)`$. The real convolution equation and its analytic continuation have the form
```math
 F(z)=\frac{n(z)^a}{2\Gamma(a)}\int_0^z F(v)F(z-v)\,dv .
```
Indeed the change $`v=zu`$ in the original beta split integral gives the coefficient $`e^{\mu_a z}/(z^a\mathrm B(a,a))`$. Deforming the contour furnishes two equal horizontal segments and one vertical segment. On the horizontal pieces the smaller child has real argument. Put $`z=t+iy`$, $`n_t=n(t)`$. Keep the smaller child transform exact and substitute $`P_0\widehat M`$ for the larger child on $`0\le v\le160/n_t`$. After division by $`P_0(z)\widehat M(z)`$, the resulting horizontal integral is
```math
 \frac{n(z)^a}{\Gamma(a)}
 \int_0^{160/n_t}v^{a-1}M(v)e^{v\log v+w(z-v)-w(z)}\,dv .
```
Changing variable to $`x=n(z)v`$ moves its endpoint to $`160n(z)/n_t`$. Continue the path to $`160`$ and straighten it. All powers use continuous principal branches on this sector. The integrand after cancellation of the Jacobian is $`\phi_a(x)e^{G(x,z)}M(v)`$ with
```math
 \phi_a(x)=x^{a-1}e^{-x}/\Gamma(a),\qquad v=x/n(z),\qquad
 G=x+v\log v+w(z-v)-w(z).
```
The [closing segment](critical-contour-remainders.md) costs less than $`10^{-12}`$ after multiplication by $`|n(z)|`$. Define
```math
 L(z)=n(z)\int_{1/64}^{160}\phi_a(x)\big(e^{G(x,z)}M(v)-1\big)\,dx .
```
The lower integration cutoff avoids a logarithm at zero. The omitted lower integral and the pure gamma mass above 160, each scaled by $`|n(z)|`$, cost less than $`10^{-23}`$ and $`10^{-41}`$, respectively. The lower estimate uses $`M(v)`$ of modulus at most 3, $`|G|<1`$ on this short interval (use $`x|\log x|\le1/e`$), and $`|n(z)|<10^5`$. For the upper estimate bound the gamma tail by its tangent exponential at 160.

## Computing the defect without subtracting large transforms

The candidate satisfies
```math
 w'(z)=n(z)-\log n(z)+c+(a+1)(d-1/z)/2+h(z),
 \quad h(z)=\sum_{j=0}^{21}c_j T_j((2z-317)/171).
```
The coefficients are the decimal rationals in the candidate file. Write $`h(z-u)=\sum \sigma_j u^j`$. With $`\langle f\rangle=\int_0^1 f(uv)\,du`$, an exact identity for $`G`$ is
```math
 G=xD(v)+v(\log x+H(v)),\quad
 D(v)=1-\left\langle\frac{e^{-ds}}{1-s/z}\right\rangle,\quad
 H(v)=-c+\left\langle-ds-\log(1-s/z)
                -\frac{a+1}2\left(d-\frac1{z-s}\right)-h(z-s)\right\rangle .
```
Here $`s`$ is the argument of the averaged function. This follows by integrating $`w'`$ from $`z-v`$ to $`z`$, with $`v n(z)=x`$. For the Taylor coefficients set $`u_0=1`$ and $`u_j=u_{j-1}/z+(-d)^j/j!`$. Then $`D_0=0`$, $`H_0=-c-(a+1)(d-1/z)/2-\sigma_0`$ and for $`j\ge1`$
```math
 D_j=-u_j/(j+1),\qquad
 H_j=\big[-d\,\mathbf1_{j=1}+1/(j z^j)+(a+1)/(2 z^{j+1})-\sigma_j\big]/(j+1).
```
The [verifier](../scripts/check_critical_saddle_residual.py) computes 52 terms after the constant. At its quadrature nodes $`|v|<6.76`$, $`|v/z|<0.081`$, $`|d z|<14`$. The tail of the series in $`G`$ is below $`10^{-48}`$ by $`|u_j|\le |z|^{-j}e^{|dz|}`$ and a geometric series. The polynomial $`h`$ is used exactly.

At the five parameter nodes of [the finite inversion](critical-right-finite.md) generate the Taylor coefficients of $`M`$ through degree 107. For each degree enclose its parameter interpolant by the middle-node midpoint plus or minus three times the largest node distance from that midpoint, by the discrete Chebyshev cardinal bound. The uniform Chebyshev interpolation error in $`M(v)`$ plus the five-node Taylor errors is less than $`3\cdot10^{-29}`$ at $`|v|\le7`$, $`\Re v\ge0`$. Indeed use the ellipse bound from the finite inversion $`6\cdot10^{-30}M_{\rm up}(\Re v)e^{10^{-4}|v|^2}`$ and the Taylor tail at radius 20 with interpolant norm at most 3. We have $`|M|<3`$ on the radius-20 disk by the [real upper grid](tilted-fourier-tail.md), the [left variance envelope](left-envelope.md), and convexity. The numerical expression for $`n(e^GM(v)-1)`$ is $`n\mathrm{expm1}(G)+xv e^G(M(v)-1)/v^2`$. The last factor starts at the variance coefficient by centering.

## Quadrature and interpolation errors

The rectangles have real centers $`t_j=88+4j`$, $`0\le j\le37`$, imaginary centers 2 and 6, and half-length 2 in each direction. They cover $`86\le t\le235`$, $`0\le y\le8`$. Conjugacy covers negative frequencies. For each rectangle bound $`L`$ at 128 equispaced points on its concentric circle of radius 4. The scaled integral is holomorphic on the larger disk of radius 16.

Here are bounds for continuation in $`z`$ and quadrature in $`x`$. In the larger $`z`$ disks, $`72\le\Re z\le252`$ and $`|\Im z|\le22`$, giving $`13.6<|n|<10^5`$ and $`|v|<11.77`$ for $`1/64\le x\le160`$. These estimates use monotonicity of $`e^{dt}/\sqrt{t^2+22^2}`$ in this range. Also $`\Re v>0`$. In the radius-4 circles $`84\le\Re z\le240`$, $`|\Im z|\le10`$, and $`|n|>23.7`$.

The bounds below use $`|h(z-s)|<0.89`$. All required arguments have $`60\le\Re(z-s)\le252`$ and $`|\Im(z-s)|<34`$, so the normalized Chebyshev argument has modulus below $`4/3`$. Then $`|T_j|\le3^j`$ and summing the 22 terms gives the assertion. When $`\Re v\ge0`$, $`|v|\le m`$, $`|z|\ge Z`$, and $`|n|\ge N`$, the averaging formulas give
```math
 \frac{|G|}{|x|}\le
 \frac{(d+1/Z)m}{2(1-m/Z)}
 +\frac{ |\log x-c|+dm/2+m/(2(Z-m))+(a+1)(d+1/(Z-m))/2+0.89}{N}.
```
Use $`|1-e^{-ds}|\le d|s|`$ for $`\Re s\ge0`$ and $`|\log(1-s/z)|\le |s/z|/(1-|s/z|)`$. For the outer $`z`$ disk and real $`x\ge1`$ this gives $`|G|<0.84 x`$. For $`1/64\le x\le1`$ use $`m=0.074`$ and obtain $`|G|<1`$. The gamma integral then gives $`|L(z)|<e^{38}`$ on these disks.

For quadrature in $`x`$, start at $`1/64`$, multiplying successive endpoints by $`5/4`$ and shortening the last cell to end at 160. For a cell $`[l,r]`$ take the complex disk centered at its midpoint of radius $`2(r-l)`$. On this disk $`\Re x\ge r/2`$, $`|x|\le1.3r`$, $`|\arg x|<0.47`$, $`|v|<8.78`$, and $`\Re v>0`$ at each radius-4 sampling point in $`z`$. The same bound gives $`|G|<0.54|x|`$ on $`|x|\ge1`$ using $`|\log x-c|<2.9`$. On $`|x|\le1`$ use $`|v|<0.043`$, $`|\log x-c|<7.6`$ and obtain $`|G|<1`$. These yield $`|n\phi_a(x)(e^GM(v)-1)|< e^{97}`$ there, using $`|x|\le208`$ and $`-\Re x+0.54|x|\le(0.54\cdot1.3-0.5)160`$. Positivity of the 72-point Gauss–Legendre weights and exactness through degree 143 give total quadrature error at most $`320e^{97}4^{-144}/(1-1/4)<10^{-38}`$.

At the real quadrature nodes the errors in $`G`$ and $`M`$ cost less than $`10^{-17}`$ in the weighted sum. Use $`4\cdot10^{-29}`$ for the combined error before multiplying by $`e^{\Re G}`$. Bound $`\phi_a(x)e^{\Re G}`$ by the maximum of $`x^{a-1}e^{-0.46x}/\Gamma(a)`$ and $`e`$, with weight sum 160 and $`|n|<10^5`$. The [recorded run](../results/critical-saddle-residual.txt) bounds all sample magnitudes before these errors by $`2.96\cdot10^{-10}`$.

To pass from the samples to the rectangle, use the degree-127 Taylor coefficients from the discrete Fourier transform on the radius-4 circle. At an interior point the normalized radius $`u`$ is at most $`\sqrt8/4`$. Discrete orthogonality bounds the sum of absolute cardinal weights by $`(\sum_{j=0}^{127}u^{2j})^{1/2}\le\sqrt2`$. With $`q=\sqrt8/16`$, Cauchy bounds the omitted Taylor coefficients and the contributions aliased to the discrete coefficients by
```math
 e^{38}\left(\frac{q^{128}}{1-q}+
    \frac{4^{-128}}{(1-4^{-128})(1-q)}\right)<10^{-48}.
```
This proves $`|L|<4.19\cdot10^{-10}`$ throughout the strip for the full parameter bracket.

## Propagation under the true posterior

The small endpoint, pure gamma tail, and rotated closing segment bring the bound on the horizontal model defect to less than $`4.19\cdot10^{-10}+2\cdot10^{-12}`$ in units $`|n(z)|`$. In units $`n_t`$ it is less than $`4.24\cdot10^{-10}`$ since $`n_t/|n(z)|=|1+iy/t|`$. In converting the unscaled residual to the absolute $`M`$ error divided by $`\widehat M(t)`$ one multiplies by $`|\widehat M(z)|/\widehat M(t)\le1`$. This follows by $`\Re J''(t+iy)>0`$ along each vertical segment and the vanishing imaginary derivative of $`\Re J`$ at $`y=0`$. For example $`J''=n(z)(d-1/z)-d+(3a-1)/(2z^2)+h'(z)`$. The first real term exceeds 0.9 for $`t\ge86`$, $`|y|\le8`$, since $`|\arg n|<0.45`$, $`|n|>25.9`$. The other terms have total modulus below 0.11 by $`|h'|<0.038`$, obtained by the same coefficient sum.

Let $`p_t`$ be the [exact smaller-child posterior density](right-mean.md). In the normalized contour equation the absolute kernel for the difference between the true and candidate transforms, divided by $`M(t)`$, is dominated by $`p_t(v)`$ times the child error divided by $`M(t-v)`$. Indeed the remaining factors are $`\rho=e^{i\mu_a y}(t/z)^a`$ and the ratio $`R_z(v)`$ from the [centered contour equation](beta-right-cutoff.md#centered-fourier-estimates). Both have modulus at most one because $`t-v\ge43>2(a-1)`$, using $`\log(1+w)\ge w/(1+w)`$ in the real logarithmic derivative estimate there. The actual contribution for $`v>160/n_t`$ and the vertical piece each cost less than $`10^{-12}/n_t`$ by the [contour bounds](critical-contour-remainders.md). Also $`n_t\mathbb E_t[v\mathbf1_{\{v\le160/n_t\}}]>4`$, and $`160/n_t<8`$.

Put $`E(t)=4.8\cdot10^{-9}+1.2\cdot10^{-10}(t-78)`$. On $`78\le t\le86`$ the [seed](critical-saddle.md) gives $`|M(z)-\widehat M(z)|/M(t)<E(t)`$, converting the relative bound at $`y=0`$ if necessary. Suppose there is a first equality for any $`y`$ on the compact frequency strip at a later tilt. Then $`\widehat M(t)/M(t)\le1+E(t)<1.00001`$, including at that first tilt, by the real component. Integrating the child error on the retained interval costs at most
```math
 \int_0^{160/n_t}E(t-v)p_t(v)\,dv
 \le E(t)-1.2\cdot10^{-10}\mathbb E_t[v\mathbf1_{\{v\le160/n_t\}}].
```
The saving exceeds $`4.8\cdot10^{-10}/n_t`$. All the other terms together cost at most $`(1.00001\cdot4.24\cdot10^{-10}+2\cdot10^{-12})/n_t`$, strictly less. This contradicts first equality. Continuity and the uniform seed make the argument valid for all frequencies simultaneously. Converting the denominator back at the end costs at most $`1/(1-E(235))`$, proving the stated $`2.38\cdot10^{-8}`$ bound.
