# Pointwise log curvature between ordinary and median-of-three Quicksort

Let $`Z=4\mu_a X_a`$ for the centered symmetric beta split-tree limit, where $`H(u)=-u\log u-(1-u)\log(1-u)`$ and $`\mu_a=\mathbb E H(U)`$ for $`U\sim\mathrm{Beta}(a,a)`$. Write $`f_a`$ for the density of $`Z`$. The [split-tree normalization and positivity proof](split-shape.md) specify the law.

**Computer-assisted theorem.** For every real $`1\le a\le2`$ and every $`-67/32\le x\le33/8`$,
```math
 (\log f_a)''(x)<-1/40 .
```
This interval contains more than 97.45% of each law and exactly one critical point of its density. This point is the **unique global maximum** on the real line and is nondegenerate. Global log-concavity on the whole parameter interval remains open. The [verifier](../scripts/check_beta_interior_window.py) builds its trial from scratch and checks the continuum bounds below. [Reproduction instructions](../REPRODUCE.md#pointwise-log-curvature-for-symmetric-beta-splits) · [Transcript](../results/beta-interior-window.txt)

## Integrating the split exactly on a polynomial

Put $`T=24`$, $`m=8`$, $`y=(t/T)^{1/m}`$, $`v=1-u`$ and $`\phi_a(t)=\mathbb E e^{itZ}`$. For $`t>0`$ set $`W_a(t)=e^{4it\log(t/T)}\phi_a(t)`$, with $`W_a(0)=1`$. The child arguments contribute $`4it[u\log u+v\log v]`$ to the phase. This cancels the entropy term in the equation for $`W`$, giving
```math
 W_a(t)=e^{4it\mu_a}\mathbb E[W_a(tU)W_a(t(1-U))].
```
The [trial construction](../scripts/beta_fractional_split.py) chooses a polynomial $`P(a,y)`$ of degrees 47 and 255 in the two variables. Its coefficients $`c_{kl}`$ in the first-kind Chebyshev bases at $`2a-3`$ and $`2y-1`$ are exact complex dyadics with denominator $`2^{112}`$. Generation uses collocation. No rate of convergence of that iteration enters the proof.

Fix $`a`$ and write $`P(a,y)=\sum_i b_i y^i`$. Set $`g_i=\Gamma(a+i/m)/\Gamma(a)`$ and $`h_k=\Gamma(2a)/\Gamma(2a+k/m)`$. The beta integral gives the polynomial for the split product,
```math
 Q(a,y)=\mathbb E[P(a,yU^{1/m})P(a,y(1-U)^{1/m})]
 =\sum_k h_k y^k [z^k]\left(\sum_i g_i b_i z^i\right)^2 .
```
The degree in $`y`$ is at most 510. Thus the verifier evaluates the entire integral at a real parameter by one polynomial square with ball coefficients.

## Uniform error on the Fourier interval

The verifier checks $`\sum_{k,l}2^k|c_{kl}|<8`$. This bounds $`|P|`$ by 8 for real $`y\in[0,1]`$ and $`a`$ on or inside the Bernstein ellipse of parameter 2 about $`[1,2]`$. We use the analogous ellipses about the four equal subintervals of $`[1,2]`$, all contained in the first ellipse by convexity. On these smaller ellipses $`p=\Re a>0.9`$ and $`|s|=|\Im a|<0.1`$. For the normalized complex beta measure the variation is $`K\,dP_p`$ with $`K<1.1`$. Indeed, for $`L=\log(U(1-U))`$, $`K^{-1}=|\mathbb E_p e^{isL}|\ge1-s^2\mathrm{Var}_p(L)/2`$, and $`\mathrm{Var}_p(L)\le2(p^{-2}+p^{-1})<4.7`$. Centering both $`H`$ and $`L`$ gives $`|\mu_a-\mu_p|\le K|s|\sqrt{\mathrm{Var}_p(H)\mathrm{Var}_p(L)}<0.09`$, using $`\sqrt{\mathrm{Var}_p(H)}\le(\log2)/2`$. [Beta variance calculation](beta-one-to-two.md#the-error-between-parameter-nodes)

Uniformly in real $`0\le t\le T`$, the residual $`R=P-e^{4it\mu_a}Q`$ is analytic on these parameter ellipses and has modulus at most $`8+1.1\cdot64\exp(4\cdot0.09T)<5\cdot10^5`$. At $`0\le t\le1/8`$, the true $`W_a(t)`$ extends analytically there with modulus below 2. For this last fact iterate the uncorrected characteristic-function recursion at finite depth. Write $`B=4(\mu_a-H)`$. Its complex beta mean is zero, $`|\Im B|<0.36`$ and $`\mathbb E_p|B|^2\le16(0.35^2+0.09^2)`$. The inductive bound $`|\phi_a(t)-1|\le10t^2`$ follows from Taylor's integral remainder for $`e^{itB}`$, the bound $`\mathbb E_p(U^2+(1-U)^2)<0.7`$, and $`U^2(1-U)^2\le1/16`$. The coefficient of $`t^2`$ is at most
```math
 1.1e^{0.36/8}\left(8(0.35^2+0.09^2)+7+100/(64\cdot16)\right)<10 .
```
Normal families and mean-square convergence on the real parameter interval give the holomorphic extension. The correcting phase has modulus one for real $`t`$.

For real $`a`$ a second bound supplies analytic control in frequency. With $`M_a(r)=\mathbb E e^{rZ}`$, the finite-depth recursion gives $`M_a(r)\le 1+13r^2`$ for $`|r|\le0.1`$. The corresponding bound on the coefficient is
```math
 e^{0.4\log2}\big(2(\log2)^2+13(2/3)+13^2(0.1)^2/16\big)<13 .
```
Here $`|B|\le4\log2`$ and the real split has $`\mathbb E(U^2+(1-U)^2)\le2/3`$. For $`|r|\le0.25`$ we also have $`M_a(r)\le e^{1000r^2}`$. For $`0.1\le |r|\le0.25`$ the ratio in this induction is at most $`2\mathbb E e^{-2000r^2 U(1-U)}\le6/(1000r^2)<1`$. The density of $`\min(U,1-U)`$ is at most 3 since the symmetric beta density is maximal at $`1/2`$, where it is at most $`3/2`$. The latter follows by normalizing $`(4u(1-u))^{a-1}`$ and using $`a\le2`$. Fatou's lemma passes the finite-depth bounds to the limit. In particular $`\mathbb E e^{0.1|Z|}<2.3`$.

For each of the four real parameter panels the verifier uses 112 first-kind Chebyshev roots. On each of the resulting 448 parameters it checks the following two bounds.

* On 1024 Chebyshev roots in $`0\le y\le1`$ the residual has modulus at most $`3\cdot10^{-20}`$. Between roots, approximate the exponential in $`R`$ by its degree-513 Chebyshev truncation. On the ellipse of parameter 2 about $`[0,1]`$, $`|y|\le9/8`$, so the exponential is at most $`\exp(4T\log2(9/8)^8)<e^{172}`$. The truncated product with $`Q`$ has degree at most 1023 and the error on the real interval is at most $`64\cdot 2 e^{172}2^{-513}`$.
* On the initial band $`0\le y\le y_0=(1/(8T))^{1/8}`$ use 256 roots in each of the 12 panels $`[y_0/2^{j+1},y_0/2^j]`$, $`0\le j<12`$, and the last panel adjoining zero. At every node the error $`|W-P|`$ is at most $`4\cdot10^{-21}`$. The independent calculation of $`\phi`$ uses the [moment recursion](../scripts/beta_transform_coefficients.py) through order 32. Taylor's integral remainder at real frequency is bounded by $`|t|^{32}\mathbb E|Z|^{32}/32!`$.

On a nonzero initial panel $`[h,2h]`$ its ellipse of parameter 2 satisfies $`\Re y\ge7h/8`$, $`|y|\le17h/8`$. Thus $`|t|\le(17/16)^8/8<0.21`$. The logarithm in the phase is taken in the right half-plane. There $`|\log y|\le 1+|\log(7h/8)|`$, and $`4mT(17h/8)^m(1+|\log(7h/8)|)<18`$ (the largest $`h`$ suffices). Hence $`|W|\le e^{18+1000(0.21)^2}<e^{65}`$. Interpolate $`W`$ there, with $`P`$ represented exactly by the same interpolation. On the remaining interval $`0\le y\le y_0/4096`$, $`|W-1|\le4mt|\log y|+3t^2<10^{-25}`$ by the real variance bound $`\mathbb E Z^2\le 16(\log2)^2/(4(1-2/3))<6`$. There interpolate $`P-1`$.

For clarity, interpolation at $`n`$ first-kind roots amplifies a node error by at most $`\sqrt{2n-1}`$, by discrete cosine orthogonality and Cauchy–Schwarz. For a function bounded by $`D`$ on the ellipse of parameter 2, the interpolation error is at most $`8D\,2^{-n}`$ by Chebyshev coefficient decay and aliasing. Applying the real $`y`$ bounds first, and then interpolation in the parameter with the complex bounds above, gives
```math
 \sup_{[1,2]\times[0,T]} |R| < 2.2\cdot10^{-17},\qquad
 \sup_{[1,2]\times[0,1/8]} |W-P| < 2\cdot10^{-18}.
```

Let $`d,e`$ be these two ceilings and $`b=7\cdot10^{-15}`$. At a first contact $`|W(t)-P(a,y)|=bt^2`$ after $`t=1/8`$, all child errors are bounded by $`e+b(tu)^2`$ at the first child and the analogous quantity at the second. The start inequality is strict, and $`|W|\le1`$ at all real frequencies. Expanding the two factors and dividing by $`t^2`$, the upper bound at contact is
```math
 64(d+2e)+(2/3)b+64(e+bT^2)^2 < b .
```
This contradiction proves the convenient error bound $`\delta(t)=b(1+t^2)`$ up to $`T`$, including the initial interval.

## All larger frequencies

Let $`F(t)=e^{t/2}|\phi_a(t)|`$. We prove $`F(t)<1/64`$ for $`t\ge T`$. For $`0\le i<384`$ set $`h=1/16`$ and $`I_i=[ih,(i+1)h]`$. The verifier bounds $`|\phi_a|`$ on each $`I_i`$ using 25 Chebyshev roots. It takes the modulus bound at the middle node, adds seven times the largest difference between node values and the middle value, and allows $`15\delta((i+1)h)`$ for the trial errors. Taking sums of absolute Chebyshev coefficients in the parameter bounds these quantities for every real parameter. Interpolation of the true $`\phi_a`$ has additional error at most $`2(2.3)(10h/4)^{25}`$ by the monic Chebyshev nodal product and $`\mathbb E|Z|^{25}/25!\le2.3\cdot10^{25}`$. The divided-difference bound for complex functions follows from the simplex integral of the derivative.

Let $`B_i`$ be the maximum of the resulting bounds on $`F`$ over $`I_i,\dots,I_{383}`$ and $`1/64`$. At a first contact $`t>T`$, partition folded split space by $`Tu\in I_i`$, $`0\le i<192`$. Then $`tu\ge ih`$ and $`t(1-u)\ge(383-i)h`$. Both child frequencies are less than $`t`$ almost surely. The exponential weights multiply without loss, so the split recursion gives $`F(t)\le(3h/T)\sum_{i<192}B_i B_{383-i}`$. The verifier checks that this sum with prefactor and the last finite-band bound are each strictly below $`1/64`$. Consequently the upper bounds for $`\int_T^\infty t^j|\phi_a(t)|dt`$ at orders 0, 1 and 2 are respectively $`1.93\cdot10^{-7}`$, $`5\cdot10^{-6}`$ and $`1.31\cdot10^{-4}`$.

## Inversion and the sign of curvature

Work with $`\pi f_a^{(j)}(x)=\Re\int_0^\infty (-it)^je^{-itx}\phi_a(t)\,dt`$. On the finite frequency band use 16-point Gauss–Legendre integration on each $`I_i`$. Taylor expansion of $`e^{-itx}\phi_a(t)`$ about the middle of a frequency cell through degree 29 leaves a remainder at most $`2.3 e^{0.1|x|}(5/16)^{30}`$. This follows by integrating the real-frequency Taylor remainder of $`e^{it(Z-x)}`$ and bounding the absolute moment by its exponential moment. After multiplication by $`t^j`$, $`j\le2`$, the polynomial is integrated exactly. The quadrature weights are positive and sum to $`T`$, so the integral and quadrature remainders together cost at most $`2T^{j+1}`$ times the stated bound. Substitution of the trial at the nodes costs at most $`b[T^{j+1}/(j+1)+T^{j+3}/(j+3)]`$, since the rule integrates $`t^j(1+t^2)`$ exactly.

For centers $`x_0=k/4`$, $`-6\le k\le16`$, take radius $`r=1/8`$. For the left extension use centers $`k/16`$, $`-33\le k\le-26`$, with $`r=1/32`$. Expand the spatial exponential in $`(x-x_0)/r`$ through degree 32 separately for the three derivatives. The additional error is at most $`2T^{j+1}(Tr)^{33}/33!`$, since the corrected trial has modulus below 2 on the real frequency band. These errors, together with the three tail bounds, are independent of the shape parameter.

On each of 32 equal shape panels convert the degree-47 parameter polynomial to its Bernstein basis. Every value is a convex combination of the 48 controls. For each spatial interval and shape panel the verifier chooses a dyadic $`s`$, combines the three spatial polynomials, propagates all three errors, and checks every Bernstein control on eight closed spatial subintervals by interval Horner evaluation. The resulting strict bound is
```math
 f_a''-2s f_a'+(s^2+1/40)f_a < 0 .
```
Dividing by the positive density and completing the square gives $`(\log f_a)''+(f_a'/f_a-s)^2+1/40<0`$. The derivative is positive at the left endpoint and negative at the right endpoint, by the same controls. Thus the strictly decreasing score has exactly one zero inside. The verifier also integrates the spatial polynomials on these cells, counting their overlap once, and sums the lower bounds **at the same parameter control** before taking the minimum. This yields a mass greater than 0.9745. The finite-band modulus bounds, multiplied by the upper endpoints squared and integrated, together with the second-order Fourier tail, also give $`\|f_a''\|_\infty<4`$.

The interval has length $`199/32`$, so its maximum height exceeds $`0.9745/(199/32)>3/20`$. A global maximizer exists by continuity and decay at infinity. If a global maximizer of height $`h`$ lay outside the interval, its derivative would vanish. Along the ray pointing away from the interval, its density at distance $`z`$ would be at least $`h-2z^2`$ by the second-derivative bound. Integration to $`z=\sqrt{h/2}`$ would put mass at least $`(2/3)h\sqrt{h/2}>0.0273`$ outside. The exterior mass is less than 0.0255. This proves uniqueness of the global maximizer. The argument permits secondary local maxima of smaller height outside the interval.

## Transfer to asymmetric beta splits

The same interval, mass bound and unique global maximum hold for $`(a,a+1)`$ and $`(a+1,a)`$, $`1\le a\le2`$, in the corresponding $`4\mu X`$ normalization. The [unordered splits and their entropy normalizations coincide exactly](asymmetric-beta.md#exact-matches-between-split-laws).

There is also an open neighborhood of the union of these two segments and the diagonal segment on which the unique global maximizer depends smoothly on both shape parameters. To see this, fix one parameter pair on a segment. On a short interval about its peak the second density derivative is strictly negative, and the first derivative has opposite strict signs at the ends. Off that short interval the supremum of the density is strictly below its peak height, by uniqueness and decay at infinity. For nearby parameter pairs the common integrable Fourier bound and pointwise convergence of characteristic functions imply uniform convergence of the densities and their first two spatial derivatives on the whole line. This preserves the height gap and the unique critical point in the short interval. Joint smoothness and the implicit function theorem give a smooth peak location there. The union of the resulting neighborhoods has the asserted property, since the locally defined peak locations agree by uniqueness. [Uniform Fourier bounds and joint parameter regularity](asymmetric-beta.md)

## Why stationarity alone leaves a gap

For the density $`g_u(x)`$ conditional on the split, put $`s_u=\partial_x\log g_u`$ and $`k_u=\partial_x s_u`$. Under the posterior split distribution proportional to $`g_u(x)\,dP_a(u)`$, differentiation gives
```math
 L=(\log f_a)''=\mathbb E k_u+\mathrm{Var}(s_u),\qquad
 L_x=\mathbb E\partial_x k_u+3\mathrm{Cov}(s_u,k_u)+\mathbb E(s_u-\mathbb E s_u)^3.
```
At an interior maximum in both variables, the parameter equation also holds. Let $`p_a(u)`$ denote the beta density and set $`\eta_u=\partial_a\log(p_a(u)g_u(x))`$, including the dependence of the child densities and the toll on $`a`$. Then
```math
 0=L_a=\mathbb E(\partial_a k_u)+2\,\mathrm{Cov}(s_u,\partial_a s_u)
          +\mathrm{Cov}\big(\eta_u,k_u+(s_u-\mathbb E s_u)^2\big).
```
This follows by differentiating a posterior expectation, which adds the covariance with $`\eta_u`$ to the expectation of the differentiated integrand. On compact parameter and position sets the conditional density stays positive up to the degenerate split endpoints, where it tends to a translated child density. For differentiation, use the characteristic function of the child with weight at least $`1/2`$ for exponential Fourier decay. The [uniform parameter derivative bounds](parameter-count.md) permit the derivatives in the integral, and differentiating the beta weight adds integrable endpoint logarithms. Both stationarity equations can involve terms of either sign, and the variance in the formula for $`L`$ can be positive. The interval proof controls $`L`$ itself. The [uniform tail theorems](beta-right-curvature.md) place all possible positive maxima for this family in a compact region. Connecting each end of the certified interval to its corresponding tail cutoff for every intermediate parameter remains open.
