# Closing the left spatial gap at the critical beta parameter

**Research note · 8 December 2026.** Computer-assisted proof awaiting independent review. Let $`a=a_*`$ be the [critical parameter](beta-transition.md), $`Z=-\mu_a X_a`$ the reflected entropy variable and $`k(s)=\log\mathbb E e^{s Z}`$. Write $`C(s,y)=\mathbb E e^{(s+iy)Z-k(s)}`$, $`F(s)=sk''(s)`$ and $`g_s(q)=e^{-iq\sqrt s\,k'(s)}C(s,q\sqrt s)`$.

**Theorem.** In the original $`48\mu_a X_a`$ coordinates, the log density has strictly negative second derivative on the whole half-line $`(-\infty,-7.125]`$. More precisely,
```math
 \Re\int_0^\infty q^2 g_s(q)\,dq>35\qquad(s\ge 2000).
```
Thus the tilted density at its mean has strictly negative second derivative by Fourier inversion, and its log curvature at that mean is strictly negative. Removing a linear tilt preserves log curvature. The [tilt check](left-contact.md#dyadic-bounds-for-the-real-transform) gives $`k(2688)-k(2000)-688(7.125/48)<-1.68`$, so convexity implies $`48k'(2000)<7.125`$. The [lower variance bound](left-envelope.md) makes $`k'`$ strictly increasing and unbounded. This gives the half-line and a strict overlap with the [critical window](critical-window.md).

The unsmoothed half-line and integral estimates hold uniformly on the entire certified parameter bracket. Indeed the spatial density polynomials and the outside probability enclosure hold on the bracket, and the scalar upper bound on $`k(2688)`$ and the secant bound at 2000 use only the variance envelope and the real transform recursion. Only the Gaussian conclusion through position 72 at the end also uses the sign in the middle of the critical window.

## Finite tilted transforms

The computation uses the same stopped-tree Fourier argument as the Beta(2,2) calculation, with new numerical bounds. Our tilted-transform input comes from the window density. Define
```math
 h_s(y)=(1+y^2/(20000+450s))^{-5},\qquad
 L_s(b)=e^{-ibs k'(s)} C(s,bs).
```
The [verifier](../scripts/check_critical_left.py) proves
```math
 \begin{aligned}
 &0.0279<F(s)<0.0335-2/s &&(400\le s\le1024),\\
 &|C(s,y)|\le h_s(y) &&(0\le s\le1024,\ 0\le y\le570),\\
 & e^{-0.0151 b^2s}\le |L_s(b)|\le e^{-0.0126 b^2s},\quad
   |\arg L_s(b)|\le0.0056 b^3s &&(400\le s\le1024,\ 0\le b\le0.8).
 \end{aligned}
 \tag{1}
```
The modulus bound by $`h_s`$ also covers the extended seed range $`400\le s\le1024`$, $`y\le0.8s`$. The phase bound in (1) uses the principal argument. This suffices when multiplying characteristic functions in the tree.

Here are the enclosures underpinning (1). Use $`z=s+iy`$ and a dyadic real center $`m`$ near $`k'(s)`$ on each tilt strip. The inverse density polynomials for the original coordinate $`v=-48Z`$ approximate $`\pi f_{-48Z}(v)`$ by polynomials of degree 67. They have the same verified order-zero error bound $`e_j`$ on each piece $`[l_j,r_j]`$ as in the window calculation. Integrate there with the 162-point Gauss–Legendre rule and positive weights. In entropy coordinates the maximum half-length is $`1/96`$. Local expansion of $`e^{z(x-m)}`$ in $`x`$ about the midpoint through degree 256 times the spatial polynomial has degree at most 323 and is integrated exactly. For the true parameter the approximating polynomial on the real piece is bounded in modulus by 100 by the window Fourier bound on the density and the order-zero remainder. For $`|z|<2200`$, the summed Gauss error is at most $`10^{-88}`$ times the maximum real weight. The verifier checks
```math
 2\cdot100\cdot92\,e^{2200/96}(2200/96)^{257}/257!<10^{-88}.
```
Using the true density at the quadrature nodes and in the integral costs at most $`2\sum_j e_j(r_j-l_j)/\pi`$ with each term multiplied by the maximum real weight on that piece. All nodal density values are enclosed; their nonnegativity allows intersecting the balls with the nonnegative half-line.

For $`\ell=\Re z`$, the omitted reflected tail $`x>7.125/48`$ costs at most
```math
 e^{322.375-(2688-\ell)7.125/48-\ell m}
```
by the [bound on the transform at 2688](left-contact.md#dyadic-bounds-for-the-real-transform). The opposite tail $`x<-84/48`$ costs at most $`p_0e^{\ell(-84/48-m)}`$ for $`\ell\ge0`$, where $`p_0=3.4\cdot 10^{-32}`$. If $`\ell<0`$, use Cauchy–Schwarz and the [real tilt bound](beta-right-cutoff.md#constants-and-real-tilts) at $`2\ell`$ to obtain $`\sqrt{p_0}e^{2\ell^2-\ell m}`$.

The real strips have width $`h=2,4,8,16,16`$ on $`[0,32]`$, $`[32,96]`$, $`[96,256]`$, $`[256,512]`$, $`[512,1024]`$, respectively. On the strip with center $`t`$, replace each quadrature mass already tilted by $`t`$ and centered at $`m`$ by its midpoint. Extremely small masses can be dropped. Add the radii or the entire discarded masses times $`e^{3h|x-m|}`$ to the error budget. This gives one positive atomic measure for the whole strip. To bound the difference between its transform and the desired transform use the preceding tail and quadrature errors at the two endpoints of $`|\ell-t|\le3h`$, shortened to $`1.5h`$ on the first strip. The underlying integrals of absolute errors and real exponential weights are convex in $`\ell`$. The radius covers all the evaluated derivative disks and the spatial quadrature estimate applies throughout them.

In the coordinate $`w=(z-t)/h`$ evaluate the centered transform of the atomic measure at $`ij/8`$ for integer $`j`$. Normalize by a positive dyadic approximation to its mass. Around each $`w=i n`$ interpolate at the 17 nearest nodes with offsets $`ij/8`$, $`-8\le j\le8`$. Write $`A`$ for the sum of the atomic real exponential moments at offsets $`\pm5h`$, with the same normalization. On the complex circle of radius 5 take $`A`$ as a bound. The interpolation error on the radius-$`R`$ disk is at most
```math
 \frac{AR}{5-R}\prod_{j=1}^8\frac{R^2+(j/8)^2}{25-(j/8)^2}.
```
This is Cauchy's interpolation formula using the node polynomial. Use $`R=0.711`$ on each rectangle, and $`R=0.9`$ with derivative circles of radius $`0.18`$ for the first three derivatives. Separately enclose the derivatives of the atomic approximation error by Cauchy using radii $`2`$ or $`0.6`$ in the first strip. Those circles stay inside the respective real strip of the error bound. All frequency and spatial bounds above are uniform on those circles. Multiplication and interpolation retain outward errors at all nodes.

For $`y`$ on the first frequency rectangle use the real parts of the second and third complex log derivatives. The first derivative of the centered phase and the value of the log modulus at zero vanish. The two integrations of the second derivative prove the modulus bounds and three integrations of the third derivative give the phase bound. In particular $`\Re k''(s+iy)>10/(20000+450s)`$ implies $`|C|\le h_s`$ by $`\log(1+x)\le x`$. On the other rectangles bound the modulus directly and the phase using its central value plus the two partial derivatives of the centered phase. Bisect unresolved rectangles. All 100 tilt strips pass.

## Variance and modulus at larger tilts

We first continue $`F(s)<0.0335-2/s`$ above 1024. Put $`a=a_*`$, $`D(r)=(1-F(r))/r+(a-1)/r^2`$ and $`c=0.9665`$. Thus $`D`$ is the negative log curvature of $`A(r)=r^{a-1}e^{k(r)-r\log r}`$. For $`R`$ of density proportional to $`A(r)A(s-r)`$ the [auxiliary convolution identity](tilt-convolution.md#application-at-all-positive-tilts) gives
```math
 D(s)\ge -a/s^2+\mathbb E\frac{D(R)D(s-R)}{D(R)+D(s-R)}.
 \tag{2}
```
Indeed differentiate $`-\log(A*A)`$ putting both derivatives on one factor. This gives $`\mathbb E D(s-R)`$ minus the variance of the log derivative of $`A(s-R)`$. Apply the [one-dimensional Brascamp–Lieb variance inequality](https://doi.org/10.1016/0022-1236(76)90004-5) to that derivative under the conditional law, whose potential has second derivative $`D(R)+D(s-R)>0`$. The factors vanish to order $`a-1>10`$ at the endpoints, so both differentiated integrals and the weighted integration by parts are finite.

At a first contact, for all $`400\le r<s`$ we have $`D(r)\ge c/r+(a+1)/r^2\ge c/(r-13)`$, since $`(a+1)/(c+(a+1)/400)>13`$. On the entire child interval $`D(r)>0.959/r`$ by the [left envelope](left-envelope.md). The folded radius $`|1-2R/s|`$ of the posterior split has potential curvature at least $`0.95s`$ by that same proof, and is consequently stochastically dominated by $`|N(0,1/(0.95s))|`$ by its decreasing density ratio. For $`s\ge1024`$ let $`p_s=2\exp(-0.475(1-800/1024)^2s)`$. Then $`\Pr(\min(R,s-R)<400)<p_s`$ and $`p_{1024}<2\cdot10^{-10}`$. When both children exceed 400, the harmonic term is at least $`c/(s-26)>c/s+26c/s^2`$. Otherwise it is at least $`0.959/s`$. Both $`p_s`$ and $`s p_s`$ decrease. The verifier checks
```math
 26c(1-p_{1024})-(c-0.959)1024p_{1024}-a>a+1,
```
so (2) contradicts first contact. This gives the global upper variance comparison at all larger tilts.

The modulus bound by $`h_s`$ continues to all $`y`$ for $`s\le1024`$, and to $`y\ge0.8s`$ when $`s>1024`$. Use the split equation under tilt; child points lie on the same ray from the origin. For $`X=y^2/(20000+450s)`$, $`r=20000/(20000+450s)`$ and $`v=1-u`$, the product of the two proposed child bounds divided by the parent bound equals
```math
 P=\left[\frac{1+X}{(1+Xu^2/(u+rv))(1+Xv^2/(v+ru))}\right]^5 .
```
At every point requiring continuation, $`X\ge0.3`$ and $`r\le\min(1,X/16)`$. Indeed beyond 570 the inequalities hold at all $`s\le1024`$ and above 1024 they hold for $`y\ge0.8s`$. The verifier bounds the uniform-split average of $`P`$ below 1. On each folded $`u`$ cell use the minimum $`m`$ of $`u^2/(u+rv)`$ and minimum $`n`$ of its reflected counterpart, calculated at opposite endpoints and the upper limit on $`r`$. Then $`P^{-1/5}\ge [1+(m+n)X]/(1+X)+mn X^2/(1+X)`$, bounded below on an $`X`$ interval by the smaller endpoint of the first term plus the second term at its left endpoint. Beyond $`X=128`$ use $`P^{1/5}\le1/[n(1+128m)]`$, since $`n\le1`$. Uniform upper sums on the split coordinate pass for 13 bounded $`X`$ intervals and the infinite remainder. The sign of $`P-1`$ is positive near the endpoints and negative in the middle, with equality when $`Xuv=r(1+r)`$. The symmetric posterior density increases toward the center, so its integral of $`P`$ is also below 1. A first contact on a ray is impossible by conditional independence of the children. This proves the continuation.

## Inversion for every tilt above 2000

Start with mass $`s\ge2000`$ and use posterior splits until each mass is at most 1024. Almost sure finiteness follows since the conditional expected sum of squared child fractions is at most $`2/3`$ by central domination of the uniform law. Let $`B`$ be the total mass of leaves smaller than 400. For $`\eta=10^{-9}`$ and $`\lambda=0.009`$,
```math
 \mathbb E e^{\lambda B}\le e^{\eta(s-512)} .
```
To verify this use the upper bound $`e^{\eta(r-512)_+}`$ for each subtree of mass $`r\ge400`$ and $`e^{\lambda r}`$ for the small terminal leaves. On a split of a parent above 1024 in which both children are at least 400, the exponent saving is at least $`400\eta`$. A split creating a smaller child has probability at most $`p_{1024}`$ and costs at most $`e^{400\lambda}`$ relative to the parent bound. The scalar inequality $`e^{-400\eta}+p_{1024}e^{400\lambda}<1`$ closes the induction on truncated trees, leaving active leaves uncounted until they stop. Use Fatou and almost sure finiteness. In particular $`\mathbb E B\le \eta s/\lambda`$.

Condition on the tree and on all draws from small leaves. If $`M_0`$ is the resulting conditional mean of $`s(Z-k'(s))`$, total variance and (1) imply
```math
 \mathbb E M_0^2\le0.0335s-0.0279\,(s-\mathbb EB)<0.00561s.
```
Write $`q=b\sqrt s`$ for $`0\le b\le0.8`$. By independence and (1), the conditional modulus lies between $`e^{-0.0151q^2}`$ and $`e^{-0.0126q^2+0.0126 b^2 B}`$. Its phase is congruent to $`b M_0+\theta`$, where $`|\theta|\le0.0056 b^3\sum r\le0.0056 q^3/\sqrt s`$. Subtract the cosine loss from the lower modulus bound. The part of the modulus up to $`e^{-0.0126 q^2}`$ costs at most half the squared phase times that factor; the rest costs at most twice the excess above it. Use Cauchy–Schwarz for the phase and the exponential bound on $`B`$, with $`0.0126b^2<\lambda`$, to conclude
```math
 \Re g_s(q)\ge e^{-0.0151q^2}
 -\tfrac12 e^{-0.0126q^2}
  \left(\sqrt{0.00561}\,q+0.0056 q^3/\sqrt{2000}\right)^2
 -2e^{-0.0126q^2}\left(e^{2\cdot10^{-9}q^2}-1\right).
```
Above $`0.8\sqrt{s}`$ use $`(1+q^2/(450+20000/s))^{-5}`$ from the Fourier envelope. For its integral with weight $`q^2`$ take the worst case $`s=2000`$. Put $`Q=0.8\sqrt{2000}`$, $`X=Q^2/460`$, $`d=10X/(1+X)`$. Convexity of $`\log(1+q^2/460)`$ as a function of $`\log q`$ gives an integrable power majorant and a tail cost at most $`Q^3(1+X)^{-5}/(d-3)`$. The [recorded checks](../results/critical-left-inversion.txt) give a positive Gaussian contribution above 238.80, two phase and small-leaf costs below 190.143 and 0.00015, and a high-frequency cost below 13.575. This proves the stated inversion margin and the left half-line theorem.

**Gaussian smoothing.** The same proof gives $`\Re\int_0^u q^2g_s(q)\,dq>0`$ for all $`u>0`$ when $`s\ge2000`$. On $`0\le u\le0.8\sqrt s`$ the displayed lower integrand, after division by its positive Gaussian main term and by $`q^2`$, is decreasing from 1. Indeed both subtracted terms become products of increasing nonnegative functions since $`0.0151>0.0126`$. Thus its cumulative integral first increases, and can only decrease after the integrand changes sign. The lower bound for the cumulative integral at $`0.8\sqrt s`$ exceeds the entire subsequent absolute cost. Integration by parts therefore preserves the strict integral sign after multiplication by $`e^{-v s q^2/2}`$ for any Gaussian variance $`v>0`$. This proves strict log curvature at the tilted mean $`k'(s)+vs`$ of the smoothed law. At any positive position with nonnegative log curvature, the [centered tilt test](gaussian-tilts.md#a-centered-test-with-variance-between-zero-and-one) forces $`v<k''(s)`$ for its centered tilt $`s`$. Hence that tilt is below 2000, and its position in the original scale has magnitude less than $`48(k'(2000)+0.041)<9`$, using the overlap inequality above. In particular the smoothed log curvature is strictly negative on $`(-\infty,-9]`$ for every $`v>0`$.

In fact the smoothed log curvature is strictly negative for every original position $`y\le72`$. It remains to cover $`-9\le y\le72`$. Use the [Gaussian comparison at the critical value](critical-window.md#gaussian-comparison-at-the-critical-value) with just the right exterior endpoint $`R=84`$. In these coordinates write $`f`$ for the original density, $`r=(\log f)'`$, $`w(x)=e^{-(x-y)^2/(2v)}`$ and $`m`$ for the posterior mean. A posterior variance at least $`v`$ again gives $`\sqrt v<140`$ by Jensen since all distances from $`y`$ to the critical window are below 94. With $`\delta=0.05`$ and $`W_R=\exp[-(R-y-\delta)^2/(2v)]`$, the intervals $`I_3=[61,62]`$ and $`I_4=[64,65]`$ have weight at least $`W_R`$. The integral of $`(R-x)wf`$ on $`I_4`$ exceeds its negative part on the exterior, whose cost is at most $`140p_0W_R`$. Thus $`m<R`$.

The covariance integrand $`(x-m)(r(x)-r(m))wf`$ is nonpositive on $`x\le R`$ by the half-line theorem and the critical window. If $`m\ge-7.125`$, use the original right-exterior upper cost $`p_0(92/0.05+(92+140)60)W_R`$ and the same strictly larger negative contribution from $`I_3`$ or $`I_4`$. If $`m<-7.125`$ then $`r(m)>56`$ by the endpoint score bound and monotonicity. Integration by parts on $`x>R`$ gives a negative boundary term and the score term $`-r(m)(x-m)wf`$ is nonpositive. Write $`D=R-m`$ and $`u=x-R`$. The remaining positive cost is at most $`p_0 W_R D/\delta`$, since $`(D+u)/(\delta+u)\le D/\delta`$ and the exponential weight ratio absorbs $`(R-y+u)(\delta+u)/v`$ as in the [Gaussian comparison proof](gaussian-window.md#gaussian-comparison). On $`I_4`$ alone the negative term exceeds $`(64-m)\cdot50\cdot5\cdot10^{-24}W_R`$, more than the exterior cost for every such $`m`$. The covariance identity then contradicts posterior variance at least $`v`$.
