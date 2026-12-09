# High frequencies at finite positive tilts

**Research note · 8 December 2026.** Computer-assisted bounds awaiting independent review. Write $`Y=\mu_a X_a`$, $`M(z)=\mathbb E e^{zY}`$, $`K(t)=\log M(t)`$ and $`C(t,y)=M(t+iy)/M(t)`$. Frequencies and tilts in this note are in entropy units. We enclose the integral
```math
 \int_\Omega^\infty y^2 |C(t,y)|\,dy
```
on every quarter-tilt interval in the indicated range. This error is uniform over spatial centers in tilted Fourier inversion. The bounds hold throughout the [certified critical parameter bracket](beta-transition.md).

## Positive real transform bounds

The positive real transform grid also works on $`12.0094953\le a\le12.0094955`$. Let $`a_0=12`$. With $`H(u)=-u\log u-(1-u)\log(1-u)`$ and $`w=u(1-u)`$, the ratio of the two beta densities is bounded above by $`D=4^{12-a}\mathrm B(12,12)/\mathrm B(a,a)<1.0005`$ since $`4w\le1`$. Digamma and gamma interval evaluations enclose $`\mu=\mathbb E H`$ and $`D`$. For $`0\le t\le1`$, $`K(t)\le b t^2`$ with $`b=0.005`$. To verify this, use the [left variance envelope](left-envelope.md) at zero. The split variance identity gives $`\operatorname{Var}H=2\mathbb E[w]\operatorname{Var}Y<0.041/30`$. For $`J=t(\mu-H)-2bt^2w`$ we have $`EJ<-0.47bt^2`$ at positive $`t`$, $`J\le0.68`$, and $`(EJ^2)^{1/2}\le t(\sqrt{0.041/30}+b/2)<0.04t`$. Thus $`Ee^J\le1`$ by the quadratic exponential remainder. Induction on the finite split tree and Fatou give the claim.

For $`t=i h>1`$ on a uniform mesh (take $`h=1/8`$ for the Fourier-tail estimates), apply convexity to the exponent of the split integral at the points $`u=j/i`$. Both child log transforms and $`-H`$ are convex in $`u`$, and exponentiation preserves convexity. Thus the piecewise linear interpolant of the exponentiated nodal bounds is an upper bound. Integrate its hat functions under $`\operatorname{Beta}(12,12)`$ and multiply by $`D`$. If $`P`$ is the second antiderivative of its density with $`P(0)=P'(0)=0`$, the left endpoint weight is $`iP(1/i)`$ and an interior weight is
```math
 w_j=i[P((j+1)/i)-2P(j/i)+P((j-1)/i)] .
```
This follows by integration by parts twice. The endpoint terms after division by $`M(t)`$ contribute $`p=2D iP(1/i)e^{\mu t}<1`$, which the verifier checks. Hence with $`K_j`$ upper bounds at previous tilts,
```math
 K(t)\le \mu t+\log\left(D\sum_{j=1}^{i-1}w_j
              e^{K_j+K_{i-j}-tH(j/i)}\right)-\log(1-p).
```
The exact beta-12 density is a polynomial of degree 22. The computation evaluates its antiderivative by ball arithmetic.

For lower bounds on $`M(ih)`$ use a second positive recursion. On each half-mesh cell $`u\in[j/i,(j+1)/i]\cap[0,1/2]`$, $`j\ge1`$, put $`v=\min((j+1)/i,1/2)`$. Its tilted integrand has integral at least the prior beta-12 mass of the cell times
```math
 D(4(j/i)(1-j/i))^{12.0094955-12}
 \exp\{ih(\mu-H(v))+k_j+k_{i-j-1}\},
```
where $`k_j`$ are lower bounds for $`K(jh)`$. The beta ratio uses the interval enclosure of the actual $`D`$, and the largest possible exponent decreases the positive power. Both child transforms are increasing on the positive axis by convexity and centering. Sum twice these lower bounds, omitting the first cell, and take the larger of its logarithm and zero, using centering again. The source uses exact antiderivatives of the degree-22 prior beta density. For a quarter-tilt interval the lower bound at its left endpoint suffices.

## Frequency moments for the smaller tilts

Put $`J_k(s)=\int_0^\infty y^k|M(s+iy)|\,dy`$ for $`k=0,1`$, and also $`k=2`$ through tilt 32 when the requested cutoff is below 35 and through tilt 16 otherwise. The verifier bounds these moments on intervals in $`s`$ of width $`1/2`$. The [critical-window verifier](critical-window.md) gives spatial polynomials for the density $`f`$ of $`48Y`$ on $`W=[-7.125,84]`$. The same polynomial error formula holds for derivatives through order four since $`2^5\cdot0.027<1`$. For the unnormalized tilted density of $`Y`$, integrate on $`W/48`$ first. Weighted absolute derivative integrals $`T_j`$ and sums of absolute endpoint derivatives $`b_j`$ can be bounded from these polynomials. In the variable $`z=48Y`$, use
```math
 T_j\ge48^j\int_W e^{sz/48}|(\partial_z+s/48)^j f(z)|\,dz,
 \qquad
 b_j\ge48^{j+1}\sum_{z\in\partial W}e^{sz/48}|(\partial_z+s/48)^j f(z)|.
```
Divide every spatial piece further into pieces of width at most $`1/8`$, recenter, form the simultaneous interval polynomials and evaluate. Multiplication by the maximum exponential weight and piece length gives the required integral upper bound. Including the dyadic interval $`s\in[l,r]`$ in those operations gives uniform bounds.

The contribution from outside $`W/48`$ has absolute value at most
```math
 E=3.4\cdot10^{-32} + \min_{r\le k\le80,\ k\in\{40,\ldots,80\}}
              \exp(K_k-(k-r)84/48).
```
The positive exponential tilt weight is at most one on the negative side. On the positive side compare to a larger exponential moment. In this display $`K_k`$ uses the real bound at integer tilt $`k`$. Integration by parts $`j`$ times on the retained compact interval therefore gives
```math
 |M(s+iy)|\le E+ T_j/y^j+\sum_{m=0}^{j-1}b_m/y^{m+1}.
```
Take the best of $`j=1,2,4`$ and the direct bounds $`E+T_0`$ and $`e^{K(r)}`$. For $`0\le y\le8192`$ sum the decreasing upper bounds for the modulus on each frequency cell with the exact integral of the frequency power. The program uses width one up to 512 and width 16 thereafter.

Here are the estimates above 8192. From the [critical Fourier envelope](critical-window.md) in entropy units, $`|M(iy)|\le\min(1,80e^{-0.0425|y|})`$ for $`|y|\le2496`$. This implies $`e^{0.028|y|}|M(iy)|<18`$ throughout this range and less than $`0.51`$ for $`350\le |y|\le2496`$. The latter bound persists to infinity. At a first violation the larger child has scaled modulus at most $`0.51`$. The smaller child also does unless its proportion is below 0.15, since $`0.15\cdot2496>350`$. The [beta tail bound](beta-transition.md#4-uniform-tail-and-parameter-differences) gives probability below 0.002 for that exception, so the multiplier is at most $`0.51+0.002\cdot18<1`$. Thus the global bound with 18 follows.

For an integer $`R>s`$, apply three lines on $`0\le\Re z\le R`$ to $`M(z)\exp(10^{-4}(z-iy)^2)`$. Completing the square on the left boundary and using $`K_R`$ on the right gives
```math
 |M(s+iy)|\le A e^{-d y},\quad d=0.028(1-s/R),\quad
 \log A=(1-s/R)(\log18+1.96)+(s/R)(K_R+10^{-4}R^2).
```
For $`y\ge8192`$ and each $`R`$ the upper bound is log-affine in $`s`$. Its integrated moments are log-convex in $`s`$ by Hölder, so use the larger of the endpoint integrals on each tilt strip. Take the best $`R\in\{45,50,55,60,65,70,75,80\}`$ above the strip.

## Repeated contour substitutions

Use the [deformed contour identity](beta-right-curvature.md#a-contour-identity-with-two-frequency-ranges) for $`z=s+iy`$. The two horizontal segments use the smaller fraction $`u<1/2`$ and child tilt $`s(1-u)`$. The factor $`(1+y^2/s^2)^{-a/2}`$ occurs at each horizontal step. The further phase ratio has modulus at most one for every step used below. Indeed its logarithm is minus an integral of
```math
 \tfrac12\log(1+(y/x)^2)-\frac{a-1}{x}\frac{(y/x)^2}{1+(y/x)^2}
```
over a horizontal interval with $`x\ge8`$, $`y\ge35`$. For $`x\ge23`$ use $`\log(1+w)\ge w/(1+w)`$. For $`8\le x\le23`$, $`g(x)=x\log(1+(35/x)^2)/2`$ is concave since $`g''(x)=35^2(x^2-35^2)/(x(x^2+35^2)^2)`$. The values at 8 and 23 both exceed $`a-1`$. Thus the integrand is nonnegative.

For cutoffs between 16 and 35, stop at parent tilt 32, so all horizontal abscissae satisfy $`x\ge16`$. The exact nonnegativity condition is $`L(x,y)=x(1+(x/y)^2)\log(1+(y/x)^2)/2\ge a-1`$. This function is increasing in both variables. Writing $`w=(x/y)^2`$, its $`x`$ derivative is $`(1+3w)\log(1+1/w)/2-1>0`$ by $`\log(1+v)\ge2v/(2+v)`$. Its monotonicity in $`y`$ follows from $`v>\log(1+v)`$ with $`v=(y/x)^2`$. At $`x=y=16`$ we have $`L=16\log2>a-1`$.

Write $`\delta=\log2-\mu`$. The unnormalized vertical source at tilt $`s`$ satisfies
```math
 |V(s,y)| \le \frac{v e^{-\delta s}}{\sqrt{s^2+y^2}}
        \int_0^y |M(s/2+ih)M(s/2+i(y-h))|\,dh .
```
Here $`v=4`$ when $`y\ge\sqrt2\,s`$, and $`v=4(4/3)^6`$ works for every frequency. Concavity of $`h\mapsto\Re[(s/2+ih)\log(s/2+ih)]`$ gives $`2^{-s}`$ for the exponential powers by symmetry. For the algebraic factors put $`b=y/s`$. The maximum of $`(1/4+h^2)(1/4+(b-h)^2)/(1+b^2)^2`$ on $`0\le h\le b`$ occurs at the midpoint or an endpoint, as follows by writing the product as a convex quadratic in $`h(b-h)`$. The midpoint gives $`1/16`$. The endpoint gives $`(1+4b^2)/(16(1+b^2)^2)`$, which is at most $`1/12`$ always and at most $`1/16`$ when $`b^2\ge2`$. Use $`4^{1-a}/\mathrm B(a,a)<4`$ and $`(a-1)/2<6`$. Since $`y^2/\sqrt{s^2+y^2}\le y`$, integrating the convolution bounds the unnormalized vertical second frequency moment beyond $`\Omega`$ by $`B_1(s)=2v e^{-\delta s} J_0(s/2)J_1(s/2)`$.

For a nonnegative function $`D`$ of the child tilt use the operator
```math
 T_{s,\Omega}D=(1+(\Omega/s)^2)^{-6}
 \int_0^{1/2}2p_a(u)e^{s(\mu-H(u))}M(su)D(s(1-u))\,du .
```
Here $`p_a`$ is the original split density. All these sources are unnormalized, so the normalizer of the large child cancels at every step. Stop a branch when its tilt lies in $`[8,16)`$ and bound its full unnormalized second frequency moment by $`J_2`$. For cutoffs below 35 the corresponding stop region is $`[16,32)`$. Otherwise use the new vertical source $`B_1`$ as above. Recursively set $`B_{k+1}(s)=B_1(s)+T_{s,\Omega}B_k`$ for $`s\ge16`$, retaining $`B_k(s)=J_2(s)`$ below 16. The remaining horizontal term after $`k`$ steps uses the normalized posterior split law. Each tilt is at most $`t`$, so its cost is at most the integral from $`\Omega`$ to infinity of $`y^2(1+(y/t)^2)^{-6k}`$. This majorant also covers paths that finish their last allowed step below 16. Thus
```math
 \int_\Omega^\infty y^2|C(t,y)|\,dy
 \le \frac{B_k(t)}{M(t)}+
 \frac{\Omega^3(1+(\Omega/t)^2)^{-6k}}{12k\Omega^2/(t^2+\Omega^2)-3}
```
whenever the last denominator is positive. The logarithmic slope of $`(1+(y/t)^2)^{6k}`$ in $`y`$ is increasing, giving the last term by integrating the tangent power bound.

Evaluate the positive split operator on 256 equal cells of $`[0,1/2]`$. Bound the density by the beta-12 density at the right endpoint times $`D<1.0005`$. Use the left endpoint for $`H(u)`$, the monotone mesh upper bound for $`K(su)`$, and the largest source over the quarter-tilt cells intersecting $`s(1-u)`$. All these replacements are in the direction of an upper bound. The parent tilt intervals also have width $`1/4`$. The program takes the best upper bound for two through twelve substitutions at cutoffs at least 35 and up to forty substitutions for smaller cutoffs. It can use a lower frequency cutoff than a particular finite inversion, since the omitted absolute integral is decreasing in the cutoff.

## Verified bounds

The [tail verifier](../scripts/check_tilted_tail.py) uses the spatial polynomial enclosures returned by the [critical-window verifier](../scripts/check_critical_window.py). Its uniform upper bounds, rounded upward, include the following values.

| Positive entropy tilt | $`\Omega=45`$ | $`\Omega=65`$ | $`\Omega=82`$ |
| --- | ---: | ---: | ---: |
| $`[48.5,60]`$ | 10.35 | 0.663 | 0.108 |
| $`[60,70]`$ | 0.000790 | $`1.41\cdot10^{-8}`$ | $`9.49\cdot10^{-12}`$ |
| $`[70,80]`$ | $`7.31\cdot10^{-6}`$ | $`7.14\cdot10^{-13}`$ | $`2.73\cdot10^{-19}`$ |
| $`[80,90]`$ | 0.000372 | $`4.44\cdot10^{-10}`$ | $`1.12\cdot10^{-15}`$ |
| $`[90,100]`$ | 0.00735 | $`6.60\cdot10^{-8}`$ | $`8.35\cdot10^{-13}`$ |

| Positive entropy tilt | $`\Omega=22`$ | $`\Omega=25`$ | $`\Omega=28`$ |
| --- | ---: | ---: | ---: |
| $`[82,86]`$ | 1.038 | 0.160 | 0.0207 |
| $`[86,90]`$ | 0.549 | 0.075 | 0.00822 |
| $`[90,95]`$ | 0.327 | 0.0392 | 0.00346 |
| $`[95,100]`$ | 0.184 | 0.0191 | 0.00153 |
