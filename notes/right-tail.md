# A comparison and smoothing argument for the right tail

**Later result.** [Paper 4, Section 8](../output/pdf/quicksort-shape.pdf#page=21) gives a second argument using a contour deformation and tilted Fourier inversion. It also estimates logarithmic curvature.

**Proof draft for review.** These notes attempt the full right-tail predictions. No claim of peer review or priority is made. See the [second proof audit](../audit/right-tail.md) for the challenged steps, checks and remaining scope limits.

## 1. Target and prior work

Use the [centered limiting comparison law](limit-law.md). For $`x>2e`$, let $`w=w(x)>1`$ solve $`x=2e^w/w`$ and set

```math
J(t)=\int_1^t 2e^s\,\frac{ds}{s},\quad
\alpha=2\log 2+2\gamma_E-1,\quad \beta=\alpha+\tfrac12,
```

```math
S(x)=-xw+J(w),\qquad H(x)=S(x)-w^2-\beta w-\tfrac12\log w.
```

Here $`\gamma_E`$ is Euler's constant. [Knessl and Szpankowski (1999)](https://dmtcs.episciences.org/en/articles/252) derived predictions by formal asymptotics. We use the corrected versions in [Fill and Hung (2019), Remarks 1.4 and 2.2](https://arxiv.org/pdf/1903.07775). The latter's Theorem 1.3 gives upper bounds $`\log f(x)\le S(x)+O(\sqrt{x\log x})`$ and $`\log(1-F(x))\le S(x)-w^2+O(w)`$. Their Proposition 2.1 implies $`\log\psi(w)=O(x)`$, where $`\psi(t)=\mathbb E e^{tZ}`$. Section 6 also uses [Theorem 1.3(b)](https://arxiv.org/pdf/1903.07775#page=3) at order $`k+1`$ for the survival function to bound the density derivative of order $`k`$. These are the only right-tail estimates used here.

**Proposed result.** For some $`A\in(0,\infty)`$,

```math
f(x)\sim A e^{H(x)},\qquad
1-F(x)\sim A e^{H(x)}/w,\qquad
\psi(t)\sim 2\sqrt\pi A\,t^{-1} e^{J(t)-t^2-\alpha t}.
```

In the notation of Fill and Hung's (1.17), (1.18) and (2.4), $`C=\log(2\sqrt\pi A)`$. In particular $`\log f(x)`$ and $`\log(1-F(x))`$ both start with $`-x\log x-x\log\log x+(1+\log 2)x+o(x)`$. These equivalents do not specify an elementary value for $`A`$.

## 2. A nearly normalized positive kernel

By symmetry, the fixed point density identity [(2.1) of Fill and Hung (2018)](https://arxiv.org/pdf/1808.00643#page=4) takes the form $`f=Tf`$, where

```math
(Tq)(x)=2\int_0^{1/2}\mathbb E\left[\frac{q(z)}{1-u}\right]du,
\qquad z=\frac{x-g(u)-uY}{1-u},\quad Y\sim F.
```

For clarity, the two halves of the integral for $`f`$ agree because the two *density* inputs coincide and convolution commutes. After making this reduction we define the linear operator $`T`$ by the displayed half-integral. Only $`q`$ varies. The law of $`Y`$ remains fixed. No symmetry of the half-integrals is assumed for a comparison function $`q`$. For $`\lambda=0,\pm1`$ put $`H_\lambda=H+\lambda/w`$ for sufficiently large $`x`$, extending each by its constant boundary value to the left of a common cutoff. Write $`q_\lambda=e^{H_\lambda}`$ and $`v=z-x`$. Use $`r=xwu=2e^wu`$. The central region is $`0<r\le 8w`$, $`|Y|\le w`$.

**Kernel estimate.** For $`x\to\infty`$,

```math
\frac{Tq_\lambda(x)}{q_\lambda(x)}
=1+\frac{1}{xw^2}\left(\lambda-\frac{1}{2(1-1/w)}\right)
+O(w^4/x^2).
\tag{1}
```

The same estimate holds with the integral restricted to the central region. On that region the measure on $`(r,Y)`$ obtained by dividing the integral by $`q_\lambda(x)`$ is

```math
e^{-r}\left[1+O(w^2/x)\right]\,dr\,dF(Y),
\qquad -2\le v\le 8.
\tag{2}
```

**Tail control.** Each $`H_\lambda`$ is eventually concave, with $`p=-H_\lambda'(x)=w+O(w/x)`$. The tangent at large $`x`$ majorizes the constant extension too, since its value at any fixed cutoff is $`J(w)+O(w^2)\to\infty`$. Thus the integrand ratio is at most $`e^{-pv}`$. The same tangent argument works for $`H_\lambda(x)+\epsilon x_+`$, $`0\le\epsilon\le1/4`$, where $`x_+=\max(x,0)`$, with $`p`$ replaced by $`p-\epsilon`$. For $`d=u/(1-u)\le1`$, using $`g(u)\le1`$ and convexity of $`\log\psi`$,

```math
\mathbb E e^{-pv}
\le \exp\{p/(1-u)-p x\,d+d\log\psi(p)\}
\le \exp\{w+O(1)-r/2\}
```

for large $`x`$, uniformly also for those tilted slopes. Indeed, $`\log\psi(p)=O(x)`$ by the same published MGF bound at $`p\le w+O(w/x)`$. In detail, $`p= w+O(1)`$ and $`\log\psi(p)\le Cx`$ uniformly over the slopes in question, so $`px-p-\log\psi(p)\ge xw/2`$ eventually and $`d\ge u`$. For the tilted comparison function the tangent at $`x`$, evaluated at the cutoff, still dominates all values to its left, since the extended log function there is nondecreasing and the tangent has negative slope. Including $`2\,du=e^{-w}dr`$ and $`1/(1-u)\le2`$, the contribution from $`r>8w`$ is $`O(e^{-4w})`$. For $`r\le8w`$ one has $`pd\le1`$ for large $`x`$. The contribution from $`|Y|>w`$ is $`O(w e^{-5w})`$ by $`\mathbb E e^{6|Y|}<\infty`$ and the same tangent bound before taking expectation. Thus both discarded terms are $`O(x^{-3})`$.

**Central expansion.** Write $`D=1-1/w`$, $`B=2w+\beta+1/(2w)+\lambda/w^2`$ and $`v_0=-1+r/w`$. Direct differentiation using $`w'=1/(xD)`$ gives

```math
H_\lambda'=-w-\frac{B}{xD},\qquad
H_\lambda''=-\frac{1}{xD}+O(w/x^2),\qquad H_\lambda'''=O(x^{-2}).
```

Since $`g(u)=1+2u\log u-2u+O(u^2)`$ and $`\log u=\log r-w-\log 2`$,

```math
v=v_0+\frac{r}{xw}\left(2w+1+2\log 2-2\log r-Y+r/w\right)+O(w/x^2).
```

This holds uniformly in the central region, including near zero since $`r\log r`$ stays bounded there. Taylor expansion of $`H_\lambda(x+v)-H_\lambda(x)`$, with the Jacobian $`1/(1-u)`$ and $`2\,du=e^{-w}dr`$, gives the normalized measure

```math
e^{-r}\left(1+\frac{Q(r,Y)}x+O(w^4/x^2)\right)\,dr\,dF(Y),
```

```math
Q=\frac rw-r(2w+1+2\log 2-2\log r-Y+r/w)
+\frac{B}{D}(1-r/w)-\frac{(1-r/w)^2}{2D}.
```

Here $`|Q|=O(w^2)`$ on this region, which also proves (2). Integrating the constant and $`Q`$ terms over all $`r>0`$ and all $`Y`$ in place of the central region costs $`O(x^{-3})`$ by exponential tails. With $`R`$ an independent mean-one exponential, $`\mathbb E[R\log R]=1-\gamma_E`$, $`\mathbb E[R^2]=2`$ and $`\mathbb E Y=0`$. Hence

```math
\mathbb E Q=-2w-\alpha-1/w+B-\frac{1-2/w+2/w^2}{2D}
=\frac{\lambda-1/(2D)}{w^2}.
```

This proves (1). The residual is summable on an integer mesh. The signs for $`\lambda=\pm1`$ are opposite since $`w^4/x^2=o(1/(xw^2))`$ and $`D\to1`$.

## 3. Comparison on an unbounded interval

The bounds here also allow comparison starting arbitrarily far out in the tail.

**A preliminary lower bound.** Restrict to $`r\le w/2`$, $`|Y|\le w`$. By (2) for $`\lambda=0`$ the retained mass is $`1-O(e^{-w/2}+w^2/x)=1-o(x^{-1/2})`$, since $`e^{-w/2}=\sqrt{2/(xw)}`$. Throughout that region $`-2\le v\le-0.4`$ for large $`x`$. Replacing $`q_0(x)`$ by $`q_0(x)e^{-\sqrt{x}}`$ increases the normalized integrand by at least $`1+0.2/\sqrt x`$. This makes the restricted mass greater than one. Positivity and continuity of $`f`$ give a positive lower comparison constant on $`[X-2,X]`$ for $`X`$ sufficiently large. Induction on intervals of length $`0.4`$ using $`f=Tf`$ therefore gives $`f(x)\ge c q_0(x)e^{-\sqrt{x}}`$ for all $`x\ge X`$.

**Strict inequalities after tilting.** For a sufficiently large fixed $`X_0`$, all $`x\ge X_0`$ and $`0<\epsilon\le1/4`$, let

```math
q^{\rm up}(x)=q_{-1}(x)e^{\epsilon x_+},
\qquad q^{\rm lo}(x)=q_{+1}(x)e^{-\epsilon x_+}.
```

For the central integral $`T_c`$, (1) implies, with an absolute $`c_1>0`$,

```math
\frac{T_c q^{\rm up}}{q^{\rm up}}\le1-\frac{c_1}{xw^2},
\qquad
\frac{T_c q^{\rm lo}}{q^{\rm lo}}\ge1+\frac{c_1}{xw^2}.
\tag{3}
```

Indeed the derivative of the central mass with respect to a signed tilt $`s`$ is the integral of $`ve^{sv}`$ against (2). This tends uniformly to $`-e^{-s}`$ for $`|s|\le1/4`$ by bounded convergence, since $`v\to-1`$ at fixed $`(r,Y)`$ and $`|v|\le8`$ on the central region. The full upper integral still has mass strictly below one by the uniform discarded-tail estimate.

For fixed $`\epsilon`$, $`f/q^{\rm up}\to0`$ at $`+\infty`$ by the published density upper bound, and $`f/q^{\rm lo}\to\infty`$ there by the preliminary lower bound. The former ratio is bounded at $`-\infty`$ by boundedness of $`f`$. If its supremum exceeded the one on $`(-\infty,X_0]`$, it would attain a positive maximum to the right, contradicting $`f=Tf`$ and the full upper integral bound. Likewise the infimum of $`f/q^{\rm lo}`$ on $`[X_0-2,\infty)`$ cannot lie below that on $`[X_0-2,X_0]`$, by the restricted lower inequality and $`v\ge-2`$ there. In the upper comparison the boundary ratio is at most $`\sup_{y\le X_0}f(y)/q_{-1}(y)`$, and in the lower comparison it is bounded below by $`\min_{[X_0-2,X_0]}f/q_{+1}>0`$. Thus the constants are uniform in $`\epsilon`$. Sending $`\epsilon`$ down to zero yields

```math
0 < c_2\le h(x):=f(x)/q_0(x)\le C_2<\infty\qquad(x\ge X_0).
\tag{4}
```

The upper bound extends globally after increasing $`C_2`$.

## 4. Removing the bounded multiplier

**Local smoothing.** We first show that $`\sup_{|b|\le 2}|h(x+b)-h(x)|\to0`$. For bounded measurable functions let

```math
(P_w h)(s)=\int_0^\infty e^{-r}h(s-1+r/w)\,dr.
```

The equation for $`h`$ and (2) give

```math
h(s)=(P_{w(s)}h)(s)+O(w(s)^2/s).
\tag{5}
```

One must justify the change in argument even though $`h`$ has no assumed uniform modulus of continuity. Fix $`Y`$ with $`|Y|\le w=w(s)`$, discard $`r<1/s`$ and $`r>8w`$, and change variable to $`\rho=w(v+1)`$ in the remaining exponential integral, using $`x=s`$ in §2. There $`|\rho-r|=O(w^2/s)`$ and

```math
\frac{d\rho}{dr}=\frac{s-Y-g'(u)+v}{s(1-u)}
=1+O(w/s),
```

since $`g'(u)=2\log(u/(1-u))`$ and $`r\ge1/s`$. The image interval endpoints differ from $`1/s`$ and $`8w`$ by $`O(w^2/s)`$. The density in the new variable differs relatively from $`e^{-\rho}`$ by $`O(w^2/s)`$ on that interval. These estimates, (4), and the discarded masses prove (5) in the supremum norm sense required.

Freeze $`w=w(x)`$ and take $`n=\lceil w^4\rceil`$. For $`|s-x|\le 3n+2`$, $`|w(s)-w|=O(n/x)`$. Exponential densities of rates $`w(s)`$ and $`w`$ have $`L^1`$ distance $`O(n/(xw))`$ by differentiation in the rate. Thus replacing the operator in (5) by $`P_w`$ there gives uniform error $`O((w^2+n)/x)`$. To iterate, restrict each exponential draw to $`r\le 3w`$, losing at most $`C_2 e^{-3w}`$ per step for the bounded $`h`$. Each retained increment lies in $`[-1,2]`$, so all intermediate states stay in the indicated interval when starting at $`x+b`$, $`|b|\le2`$. More explicitly, let $`L`$ be the subprobability operator $`P_w`$ with $`r\le3w`$ imposed. In the identity $`h-L^nh=\sum_{j=0}^{n-1} L^j(h-Lh)`$, each term only tests the one-step defect in the indicated interval. Its absolute value is at most $`O((w^2+n)/x+e^{-3w})`$. Also $`\|(P_w^n-L^n)h\|_\infty\le n e^{-3w}\|h\|_\infty`$. Telescoping and restoring the discarded draws gives

```math
h(x+b)=(P_w^n h)(x+b)+o(1)
```

uniformly in $`b`$, since $`n((w^2+n)/x+e^{-3w})\to0`$. The displacement now has law $`-n+G_n/w`$ with $`G_n`$ gamma of shape $`n`$ and rate 1. Its density is unimodal with maximum $`O(w/\sqrt n)`$ by Stirling's formula. Its $`L^1`$ distance from a translate by $`b`$ is at most twice its maximum times $`|b|`$, by integration of the absolute derivative. This proves the claimed local smoothing.

**Propagation from a short boundary interval.** Fix $`X`$ arbitrarily large and write $`I_X=[X-2,X]`$. For $`x\ge X`$ the lower comparison of §3 applies verbatim on $`[X-2,\infty)`$, since the central integral sees only this half-line. It gives $`f(x)/q_{+1}(x)\ge\inf_{I_X} f/q_{+1}`$ after removing the tilt.

For the upper bound, take the maximum $`M`$ of $`f/q^{\rm up}`$ on $`[X-2,\infty)`$, attained by the decay at infinity. If it exceeds the maximum on $`I_X`$, it occurs at some $`s>X`$. On the central region $`f(z)\le M q^{\rm up}(z)`$. On the complement, (4), global boundedness of $`q_0/q_{-1}`$ and the untilted discarded-tail bound of §2 imply

```math
M\le M\left(1-\frac{c_1}{s w(s)^2}\right)+O(s^{-3}e^{-\epsilon s}).
```

But $`M\ge f(s)/q^{\rm up}(s)\ge c_2 e^{-\epsilon s}`$, which contradicts this inequality for sufficiently large $`X`$ independently of the tilt. Thus, sending $`\epsilon`$ to zero,

```math
\inf_{y\in I_X}\frac{f(y)}{q_{+1}(y)}\ \le\ \frac{f(x)}{q_{+1}(x)},
\qquad
\frac{f(x)}{q_{-1}(x)}\ \le\ \sup_{y\in I_X}\frac{f(y)}{q_{-1}(y)} \qquad (x\ge X).
```

Since $`q_{\pm1}/q_0\to1`$ and the oscillation of $`h`$ on $`I_X`$ tends to zero, the entire tail oscillation tends to zero. This proves $`h\to A`$ with $`0<A<\infty`$.

## 5. Integrating the density

As $`H'(x)\sim-w`$ and $`w'/w^2\to0`$, l'Hôpital's rule gives $`\int_x^\infty e^{H(y)}dy\sim e^{H(x)}/w`$. This proves the survival equivalent.

For the MGF let $`t\to\infty`$ and $`m=2e^t/t`$. The phase $`ty+S(y)`$ has its maximum $`J(t)`$ at $`y=m`$, with second derivative $`-1/[y(1-1/w(y))]`$. On $`|y-m|\le m^{3/5}`$ the phase is

```math
J(t)-\frac{(y-m)^2}{2m(1-1/t)}+O(m^{-1/5}),
```

since its third derivative is $`O(m^{-2})`$ there. The remaining exponent $`H-S`$ varies by $`O(tm^{-2/5})=o(1)`$ there. The density equivalent is uniform throughout this moving interval. Outside it, but above the fixed cutoff, $`H-S`$ is bounded above and concavity of the phase gives a loss of at least $`c m^{1/5}`$ at both endpoints, increasing at least linearly with slope magnitude $`c m^{-2/5}`$ farther out by the tangent bounds. Thus the outer integrals are $`O(m^{2/5}\exp[J(t)-c m^{1/5}])`$, negligible even after the $`e^{-t^2}`$ factor in the main term. Below the fixed cutoff the MGF contribution is at most $`e^{O(t)}`$. Therefore Gaussian integration gives

```math
\psi(t)\sim A\sqrt{2\pi m(1-1/t)}\,
e^{J(t)-t^2-\beta t}t^{-1/2}
\sim 2\sqrt\pi A\,t^{-1} e^{J(t)-t^2-\alpha t}.
```

This argument concerns the limiting law. It gives no automatic tail estimate uniform in finite $`n`$.


## 6. Right derivatives via the differentiated integral equation

There is a way to handle each fixed derivative order without differentiating an asymptotic equivalent. **Additional draft claim.** For every fixed nonnegative integer $`k`$,

```math
f^{(k)}(x)\sim (-1)^k w(x)^k A e^{H(x)}.
```

In particular this would give eventual alternating signs on the right as conjectured in [Fill and Hung (2018), Remark 1.3(b)](https://arxiv.org/pdf/1808.00643#page=3). It would give no information on the location or number of sign changes before that tail.

Let $`T_k`$ denote $`T`$ with the extra factor $`(1-u)^{-k}`$ in the integrand. Bounded derivatives and $`u\le1/2`$ justify differentiation under the integral, giving $`f^{(k)}=T_k f^{(k)}`$. Use $`q_{\lambda,k}=w^k q_\lambda`$ with $`w`$ frozen at the cutoff for smaller arguments. The estimates (1)–(2) continue to hold for $`T_k,q_{\lambda,k}`$ with constants allowed to depend on $`k`$. Indeed, in the central region the additional normalized factor is

```math
(1-u)^{-k}\left(\frac{w(x+v)}{w(x)}\right)^k
=1+\frac{k}{xw}\left(r+\frac{-1+r/w}{D}\right)+O_k(w^2/x^2).
```

The extra first-order term integrates to zero against $`e^{-r}dr`$ on $`(0,\infty)`$ since $`D=1-1/w`$. On the discarded region the earlier tangent bound works with $`H_\lambda+k\log w`$, still eventually concave with slope $`-w+O_k(w/x)`$ and with the same constant extension convention. The extra Jacobian factor is bounded by $`2^k`$. These arguments are for each fixed $`k`$, with the comparison threshold allowed to increase with $`k`$.

Apply the upper comparison in §3 to $`|f^{(k)}|\le T_k |f^{(k)}|`$ with the tilted $`q_{-1,k}`$. For decay of this tilted ratio at infinity, use [Fill and Hung (2019), Theorem 1.3(b)](https://arxiv.org/pdf/1903.07775#page=3) at order $`k+1`$. We obtain a globally bounded signed function $`h_k=f^{(k)}/q_{0,k}`$. The upper bound applies to its absolute value even at zeros. From this point we use the equation for the **signed** derivative, without replacing it by an equality for its absolute value. The local smoothing proof in §4 uses only boundedness, the exact integral equation and (2) with the discarded-tail estimate. Thus $`\sup_{|b|\le2}|h_k(x+b)-h_k(x)|\to0`$.

Finally, $`h_0(x)\to A`$. If $`h_{k-1}(x)\to a_{k-1}`$, integrate $`f^{(k)}`$ over $`[x,x+1/w(x)]`$ and divide by $`w(x)^{k-1}q_0(x)`$. The normalized difference of the endpoint values of $`f^{(k-1)}`$ tends to $`a_{k-1}(e^{-1}-1)`$. The normalized integral equals

```math
\int_0^1 h_k(x+r/w)\left(\frac{w(x+r/w)}{w}\right)^k
\frac{q_0(x+r/w)}{q_0(x)}\,dr
= h_k(x)(1-e^{-1})+o(1).
```

Here $`w=w(x)`$, and the two ratios converge uniformly to $`1`$ and $`e^{-r}`$ by the derivative estimates of §2. Hence $`h_k(x)\to-a_{k-1}`$, proving the induction.


### Algebra check

The [exact arithmetic script](../scripts/check_kernel.py) checks the integrated first-order coefficient from the slope, curvature and Jacobian terms including arbitrary derivative order. After multiplying the difference by $`w^3(1-1/w)`$ it is a polynomial of degree at most four in $`w`$ and affine in each of $`\log 2,\gamma_E,\lambda,k`$ separately, treated as formal variables. The script checks a full interpolation grid using rational numbers. This tests cancellation only. The analytic estimates and comparison arguments require separate review.
