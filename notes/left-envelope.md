# Explicit variance bounds along the entire left tilt

**Research note · 8 December 2026.** Proposed proof awaiting independent review. For the binary split law with parameter $`a`$, set $`Z=-Y_a=-\mu_a X_a`$ and $`k(t)=\log\mathbb E e^{tZ}`$. This is the sign convention of the [left-tail analysis](beta-left-curvature.md). The bounds here do not assume log-concavity of the limit law.

**Theorem.** Throughout $`12\le a\le12.01`$, for all $`t\ge0`$,
```math
 \boxed{\qquad \frac{0.021}{t+17.5}<k''(t)<\frac{0.041}{t+15}.\qquad}
 \tag{1}
```
The upper estimate holds for all $`a\ge12`$. In particular this gives numerical variance bounds for every left tilt at the [certified local threshold](beta-transition.md), including arbitrarily large tilts.

## The variance recursion

Use $`U\sim\operatorname{Beta}(a,a)`$, $`v=1-u`$, $`w=uv`$, $`H=-u\log u-v\log v`$, $`\mu=\mathbb EH(U)`$ and independent copies of $`Z`$ in the split equation
```math
 Z\stackrel{d}=H(U)-\mu+U Z_1+(1-U) Z_2 .
```
At tilt $`t`$ the posterior split density is
```math
 p_t(u)=\frac{w^{a-1}}{\mathrm B(a,a)}
 e^{t(H-\mu)+k(tu)+k(tv)-k(t)} .
```
All derivatives used here exist by the [exponential moment bounds](split-shape.md). Put $`F(t)=t k''(t)`$ and $`A(u)=H-\mu+u k'(tu)+v k'(tv)`$. Conditional on the split, the copies have tilts $`tu,tv`$, and $`A`$ is the conditional mean. The law of total variance gives
```math
 F(t)=E[uF(tu)+v F(tv)]+t\operatorname{Var}(A),
 \tag{2}
```
where $`E`$ and variance refer to $`p_t`$. Write $`Q=-\log p_t`$. In the $`u`$ coordinate,
```math
 \begin{aligned}
 A'&=\log(v/u)+k'(tu)-k'(tv)+F(tu)-F(tv),\\
 Q''&=(a-1)\frac{1-2w}{w^2}
       +\frac{t}{w}-t\left(\frac{F(tu)}u+\frac{F(tv)}v\right).
 \end{aligned}
 \tag{3}
```

## A bound for symmetric functions of the split

Let $`K=0.041`$ and $`\lambda=2(a-1)+(1-K)t`$. When $`F(s)\le K`$ for $`0\le s<t`$, we have $`Q''\ge\lambda/w\ge4\lambda`$. These inequalities hold also at $`t=0`$. For $`r=|1-2u|`$, the folded potential $`P(r)=Q((1-r)/2)`$ is even on extension and has $`P''\ge\lambda`$. Its density on $`[0,1]`$ is $`e^{-P}`$ by symmetry. Integrating by parts gives $`E r P'=1`$ and $`E r^3 P'=3E r^2`$. Thus
```math
 E r^2\le 1/\lambda,\qquad E r^4\le3/\lambda^2.
 \tag{4}
```

We use the extra symmetry of $`A`$ to gain an additional $`4\lambda`$ in a one-dimensional variance bound,
```math
 \operatorname{Var}(A)\le E\frac{(A')^2}{Q''+4\lambda}.
 \tag{5}
```
Indeed define $`h(u)=p_t(u)^{-1}\int_0^u (EA-A(z))p_t(z)\,dz`$. This is odd about $`1/2`$, is $`O(w)`$ and has bounded derivative by the endpoint behavior of $`p_t`$. Since $`h'-Q'h=EA-A`$, integration by parts yields
```math
 \operatorname{Var}(A)=E A'h=E[(h')^2+Q''h^2].
```
On either side of the midpoint put $`d=u-1/2`$. Expanding the square and integrating by parts gives
```math
 E(h'-h/d)^2=E(h')^2-E[(Q'/d)h^2].
```
The boundary terms vanish at the midpoint since $`h=O(d)`$ there and at the endpoints since $`p_t`$ vanishes and $`h=O(w)`$. As $`Q'/d\ge4\lambda`$, we get $`E(h')^2\ge4\lambda E h^2`$. Cauchy–Schwarz on $`E A'h`$ proves (5).

## Upper bound

Write $`B(t)=Kt/(t+D)`$, $`D=15`$. Suppose $`F(s)\le B(s)`$ for $`0\le s<t`$ and define the nonnegative deficits $`D_i=B(ti)-F(ti)`$ for $`i=u,v`$. In particular (3)–(5) apply. We have
```math
 |A'|\le(1+K/2)|\log(v/u)|+\max(D_u,D_v).
```
Indeed $`|k'(tu)-k'(tv)|\le K|\log(v/u)|`$ by integration, and this difference has sign opposite to $`\log(v/u)`$. Also $`|B(tu)-B(tv)|\le K r`$ by the explicit formula and $`2r\le|\log(v/u)|`$. With $`\theta=Kt/\lambda`$, apply $`(x+y)^2\le x^2/(1-\theta)+y^2/\theta`$ for $`t>0`$ in (5). The deficit term in $`t\operatorname{Var}(A)`$ is at most
```math
 E\frac{w\max(D_u,D_v)^2}{K(1+4w)}
 \le E[u D_u+v D_v],
```
since $`0\le D_i\le K`$. The first term uses
```math
 \frac{w\log^2(v/u)}{1+4w}
 =\frac{(1-r^2)\operatorname{arctanh}^2 r}{2-r^2}
 \le \frac{r^2}{2-r^2}\le\frac{r^2+r^4}{2}.
```
For the middle inequality differentiate $`r/\sqrt{1-r^2}-\operatorname{arctanh}r`$. Hence (2) and (4) give
```math
 F(t)\le E[uB(tu)+vB(tv)]+
 \frac{(1+K/2)^2 t(1+3/\lambda)}{2\lambda(\lambda-Kt)} .
 \tag{6}
```
For the gap to the proposed upper bound use
```math
 B(t)-uB(tu)-vB(tv)
 =\frac{K D t w(2D+t)}{(D+t)(D^2+Dt+w t^2)}.
 \tag{7}
```
Replacing $`w`$ in the denominator by $`1/4`$ and averaging gives a lower bound $`KDt(1-1/\lambda)/((D+t)(2D+t))`$. This strictly exceeds the error in (6) even after dividing both terms by $`t`$ and evaluating at zero. It suffices to check $`\lambda=22+(1-K)t`$ since increasing $`\lambda`$ improves both sides. At this value the polynomial
```math
 2 K D(\lambda-1)\lambda(\lambda-Kt)
 -(1+K/2)^2(\lambda+3)(t+D)(t+2D)
```
has coefficients larger than $`785,16,0.47,0.039`$ in ascending powers, by rational arithmetic.

For initialization at $`t=0`$, use (5) on $`A=H-\mu`$, without the deficit term. The resulting bound on $`\operatorname{Var}(H)`$ is at most the coefficient of $`t`$ in the error term of (6). The coefficient of $`t`$ in the expected gap (7) is $`(1-E[U^2+(1-U)^2])K/D`$, using the prior. Since $`k''(0)=\operatorname{Var}(H)/(1-E[U^2+(1-U)^2])`$, the strict comparison just proved gives $`k''(0)<K/D`$. Continuity starts the induction, and (6)–(7) rule out a first contact at any $`t>0`$.

## Lower bound

Now restrict to $`12\le a\le12.01`$. In the folded coordinate $`r`$, put $`u=(1-r)/2`$, $`v=(1+r)/2`$. The bounds on $`F`$ imply
```math
 \frac{2(a-1)r}{1-r^2}\le P'(r)
 =\frac{2(a-1)r}{1-r^2}
 +t\left(\operatorname{arctanh}r-\frac{k'(tv)-k'(tu)}2\right)
 \le\frac{(2(a-1)+t)r}{1-r^2}.
```
Consequently $`r`$ is stochastically between the folded radii for prior beta parameters $`a+t/2`$ and $`a`$, in that order, by the monotone density ratios. This gives
```math
 E r^2\ge\frac1{2a+1+t},\qquad
 E\frac{r^2(1+r^2)}{(1-r^2)^2}\le
 \frac{a+1}{2(a-1)(a-2)} .
 \tag{8}
```
Here $`E_0`$ denotes prior expectation, for which the squared radius has law $`\operatorname{Beta}(1/2,a)`$. Use the test $`J=rP'(r)-1`$. Integration by parts gives
```math
 EJ=0,\quad E J^2=1+E r^2P'',\quad E[A J]=E[r\partial_r A].
```
Put $`g(r)=r(1+r^2)/(1-r^2)`$. We have
```math
 r^2P''\le\frac{2(a-1)r^2(1+r^2)}{(1-r^2)^2}+\frac{t r^2}{1-r^2}
 \le\frac{g(r)P'(r)}{1-K}.
```
For the last step use $`P'\ge2(a-1)r/(1-r^2)+(1-K)tr`$. Because $`g'`$ is increasing, integration by parts and stochastic comparison give
```math
 E[gP']=Eg'\le E_0 g'=2(a-1)E_0\frac{r^2(1+r^2)}{(1-r^2)^2}
 =\frac{a+1}{a-2}\le1.3 .
```
All endpoint terms vanish since $`a\ge12`$. Thus $`E J^2\le1+1.3/(1-K)`$.

For the lower comparison now take $`B(t)=bt/(t+D)`$, $`b=0.021`$, $`D=17.5`$. Suppose $`F(s)\ge B(s)`$ for $`0\le s<t`$. Set $`D_i=F(ti)-B(ti)`$ for $`i=u,v`$ and $`\mathcal D=E[uD_u+vD_v]`$. By (3),
```math
 -E[r\partial_r A]
 \ge (1-K-b/2) E r^2-\tfrac12 E[r D_v].
```
Indeed $`\operatorname{arctanh}r\ge r`$ and $`F(tv)-F(tu)\le b r+D_v`$. Cauchy–Schwarz gives $`(E[rD_v]/2)^2\le\mathcal D(K/2)E r^2`$ since $`v\ge1/2`$ and $`D_v\le K`$. Consequently
```math
 (1-K-b/2) E r^2
 \le\sqrt{\operatorname{Var}(A)E J^2}+\sqrt{\mathcal D(K/2)E r^2}.
```
Apply Cauchy–Schwarz again and use (4) and (8). We obtain
```math
 \begin{aligned}
 \mathcal D+t\operatorname{Var}(A)
 &\ge \frac{t(1-K-b/2)^2(E r^2)^2}{E J^2+t(K/2)E r^2}\\
 &>\frac{0.378 t}{(25.02+t)^2}
 >\frac{bDt}{(t+D)(t+2D)}\qquad(t>0).
 \end{aligned}
```
Indeed $`(1-K-b/2)^2/(1+1.3/(1-K)+K/(2(1-K)))>0.378`$, and the last inequality follows by multiplying out the quadratic polynomials after division by $`t`$. The final fraction bounds (7) above with $`b`$ replacing $`K`$, since the gap increases with $`w\le1/4`$. Equation (2) excludes a first contact. At $`t=0`$ there is no deficit, and the displayed Cauchy–Schwarz bound gives $`\operatorname{Var}(H)>0.378/(25.02)^2>b/(2D)`$, so $`k''(0)>b/D`$ by the variance identity and $`1-E[U^2+(1-U)^2]\le1/2`$. This proves (1).
