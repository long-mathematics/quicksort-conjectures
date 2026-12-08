# A variance barrier for every left tilt from the split recursion

**Research note · 8 December 2026.** Proposed proof awaiting independent review. In the entropy normalization $`Y_a=\mu_a X_a`$, write $`Z=-Y_a`$ and $`k(s)=\log\mathbb E e^{sZ}`$. Here $`Z`$ has the sign convention of the [left-tail argument](beta-left-curvature.md). Throughout this note $`a\ge1`$. No log-concavity assumption on the density of the fixed law is needed for the variance bound.

**Theorem.** For every $`s>0`$,
```math
 0< s k''(s) \le 1-\frac{2\Delta(s)+\Delta(s)^2}{s}<1,
 \qquad
 \Delta(s)=\frac{4^{1-a}}{\mathrm B(a,a)}
 \left(\exp\!\left((\log 2-\mu_a)s+2k(s/2)-k(s)\right)-1\right)>0.
 \tag{1}
```
In particular the variance of $`Y_a`$ under tilt $`-s`$ is strictly less than $`1/s`$. The beta split under that tilt is more concentrated about $`1/2`$ in the sense that its density relative to the untilted beta law decreases strictly with $`|u-1/2|`$.

## A convolution inequality

The terminology *log-concavity of order* $`a`$ for densities of the form $`x^{a-1}e^{L(x)}`$ with $`L`$ concave is as in [Saumard and Wellner, *Log-concavity and strong log-concavity*, Definition 2.15](https://arxiv.org/pdf/1404.5886#page=8). Here we need a local quantitative bound for the self-convolution after removing the power of order $`2a`$.

Take $`F(x)=x^{a-1}e^{L(x)}`$ for $`x>0`$, $`C=F*F`$ on the positive half-line, and fix $`s>0`$. Assume $`L`$ is continuous at zero, twice continuously differentiable on $`(0,s+\epsilon)`$, and concave on $`(0,s)`$. Define
```math
 m=\frac{s F(s/2)^2}{C(s)},\qquad m_0=\frac{4^{1-a}}{\mathrm B(a,a)},\qquad \Delta=m-m_0 .
```
Then
```math
 -s^2(\log C)''(s)\ \ge\ 2a-1+2\Delta+\Delta^2,\qquad \Delta\ge0 .
 \tag{2}
```
If $`L`$ is nonaffine on $`(0,s)`$ then $`\Delta>0`$.

**Proof.** Rescaling the argument of $`F`$ reduces to $`s=1`$. First let $`\lambda=a-1>0`$. Write $`\rho=(\log F)'`$. Let $`X`$ have density $`F(x)F(1-x)/C(1)`$ on $`(0,1)`$. Since $`F(0+)=0`$, differentiating once on each factor gives
```math
 -(\log C)''(1)=-\operatorname{Cov}(\rho(X),\rho(1-X)).
```
In detail, $`F'`$ is integrable at zero since $`F`$ is increasing there by concavity of $`L`$ and $`\lambda>0`$. Extending by zero, $`F`$ has no jump there. Thus $`C'=F'*F`$ and $`C''=F'*F'`$ locally at 1, by cutting off the factors above $`1+\epsilon/2`$ and differentiating in the sense of distributions. The last integral is continuous there by splitting it at the midpoint and keeping the large argument bounded away from zero.

Put $`c=1/2`$ and $`R=|X-c|`$. Its density $`w(r)=2F(c-r)F(c+r)/C(1)`$ for $`0<r<c`$ satisfies $`w(0)=2m`$ and $`w(c)=0`$. Write
```math
 p(r)=\rho(c-r)-\rho(c),\qquad q(r)=\rho(c)-\rho(c+r),\qquad D=p+q.
```
Thus $`w'=-D w`$, $`\mathbb E D=2m`$. By symmetry of $`X`$,
```math
 -(\log C)''(1)=\mathbb E(pq)+\tfrac14(\mathbb E p-\mathbb E q)^2
 =m^2+\operatorname{Cov}(p,q).
```
All expectations on the right are under $`w`$. The large-argument function $`q`$ is bounded.

A subscript zero denotes the baseline $`L=0`$, so
```math
 p_0(r)=\lambda((c-r)^{-1}-c^{-1}),\qquad
 q_0(r)=\lambda(c^{-1}-(c+r)^{-1}).
```
The functions $`p-p_0`$ and $`q-q_0`$ are nondecreasing by concavity, as is $`p_0-q_0`$ by its formula. Consequently $`\operatorname{Cov}(p-q_0,q-q_0)\ge0`$ by the independent-copy formula for covariance. Expanding this and using $`\mathbb E(Dq_0)=\mathbb E q_0'`$ by integration by parts gives
```math
 \begin{aligned}
 -(\log C)''(1)
 &\ge m^2+\operatorname{Cov}(D-q_0,q_0)\\
 &=(m-\mathbb E q_0)^2+\mathbb E(q_0'-q_0^2).
 \end{aligned}
 \tag{3}
```
This is equality at the baseline.

The ratio $`w/w_0`$ is proportional to $`\exp(L(c-r)+L(c+r))`$, hence is nonincreasing. Thus $`m\ge m_0`$, strictly if $`L`$ is nonaffine since then the ratio is nonconstant. Also $`\mathbb E q_0\le\mathbb E_0 q_0`$ and $`\mathbb E(q_0'-q_0^2)\ge\mathbb E_0(q_0'-q_0^2)`$, by monotonicity of $`q_0`$ and the opposite monotonicity of $`q_0'-q_0^2`$. These comparisons also follow by taking covariances with $`w/w_0`$ under $`w_0`$. At the baseline
```math
 C_0(t)=\mathrm B(a,a)t^{2a-1},\qquad
 m_0-\mathbb E_0 q_0=(\log C_0)'(1)-\rho_0(c)=1.
```
Therefore (3) exceeds or equals its baseline value $`2a-1`$ plus $`(1+\Delta)^2-1`$, as claimed.

For $`a=1`$, pass to the limit $`a\downarrow1`$ with $`L`$ fixed. Indeed $`C(t)=2\int_0^{t/2}F(x)F(t-x)\,dx`$. Both derivatives in $`t`$ may be taken on the large argument and the moving endpoint, giving convergence of $`C,C',C''`$ at 1 by dominated convergence. The strict comparison $`m>m_0`$ for nonaffine $`L`$ follows from the same density ratio at $`a=1`$. This proves (2).

### Why the lower bound on the order matters

For $`0<a<1`$ the general preservation assertion fails. Take $`F(x)=x^{a-1}\mathbf1_{\{0<x\le1\}}`$. Then $`C(s)/s^{2a-1}`$ is $`\mathrm B(a,a)`$ up to $`s=1`$, and for $`1<s<2`$ it equals
```math
 \mathrm B(a,a)-2\int_0^{1-1/s}(u(1-u))^{a-1}\,du
 =\mathrm B(a,a)-\frac2a(s-1)^a(1+O(s-1)).
```
The logarithm violates the midpoint inequality at $`1,1+h,1+2h`$ for small $`h>0`$, since $`2^a<2`$. The same strict violation holds for smooth enough inputs $`L_n(x)=-n(x-1)_+^3`$ for all sufficiently large $`n`$, by dominated convergence at the three fixed arguments. These functions are concave and twice continuously differentiable. This example concerns the general convolution argument. It does not decide the tilt bound for the specific split law below parameter 1.

## Application at all positive tilts

For $`U\sim\operatorname{Beta}(a,a)`$, $`V=1-U`$ and $`H=-U\log U-V\log V`$, the reflected law satisfies
```math
 Z\stackrel d=H-\mu_a+U Z_1+V Z_2
```
with independent inputs. The [exponential moment bounds](split-shape.md) make $`k`$ smooth. Set $`L(s)=k(s)-s\log s`$, $`L(0)=0`$. The split equation and the substitution $`x=su`$ give exactly
```math
 C(s)=\mathrm B(a,a)s^{2a-1}\exp\!\left(\mu_a s+L(s)\right).
```
Initially $`L''(s)=k''(s)-1/s<0`$. At a first zero $`s>0`$ the hypotheses of (2) hold with $`L`$ strictly concave on $`(0,s)`$. The displayed identity and (2) give $`-s^2 L''(s)\ge2\Delta+\Delta^2>0`$, a contradiction. Hence (2) applies everywhere, and substitution of the formula for $`C`$ gives (1). The tilted split density relative to the original one is proportional to $`\exp(L(su)+L(s(1-u)))`$, which proves the strict comparison.

## A lower bound at all larger tilts

Fix any $`T>0`$, write $`\sigma^2=k''(0)`$ and $`\kappa_3=k'''(0)`$, and put
```math
 b_T=\frac{T\sigma^2}3\min\{1,\exp(T\kappa_3/\sigma^2-2k(T))\}>0 .
```
The same split argument gives the other direction
```math
 s k''(s)\ge \frac T3\min_{0\le t\le T} k''(t)\ \ge b_T
 \qquad(s\ge T).
 \tag{4}
```
Thus one finite tilt and the first three moments give a positive lower bound on this scaled variance on the entire remaining half-line.

Indeed let $`V(t)=t k''(t)`$, and at tilt $`t`$ draw the split from its tilted law. Select $`B=U`$ with probability $`U`$ and $`B=1-U`$ otherwise. Conditional on the split the two inputs have independent tilts $`tU`$ and $`t(1-U)`$. The law of total variance yields
```math
 V(t)\ge\mathbb E_t[U V(tU)+(1-U)V(t(1-U))]=\mathbb E_t V(tB).
```
Starting at $`s>T`$, iterate the random step $`t\mapsto tB`$ until first reaching $`W\le T`$. The expected multiplier at each step is at most $`(a+1)/(2a+1)`$ by the strict comparison with the untilted split applied to $`U^2+(1-U)^2`$. Consequently the unstopped process tends to zero in mean and the stopping time is finite almost surely. Iterating the inequality up to the stopping time truncated at $`n`$ and passing to the limit gives $`V(s)\ge\mathbb E V(W)`$, by boundedness of $`V`$ on $`[0,s]`$.

For a step starting at $`t>T`$, write $`z=T/t`$. The density of $`B`$ is $`2u`$ times the symmetric tilted split density. Its ratio to $`u`$ is nondecreasing for $`0<u\le1/2`$, since $`a\ge1`$ and the posterior comparison above holds. Thus for $`0\le y\le1/2`$,
```math
 \Pr_t(B\le yz\mid B\le z)
 \le\frac{\Pr_t(B\le yz)}{\Pr_t(B\le \min(z,1/2))}
 \le\left(\frac{yz}{\min(z,1/2)}\right)^2\le4y^2 .
```
The middle inequality follows by comparing with density proportional to $`u`$ on $`(0,\min(z,1/2))`$. This bound also holds for $`\Pr(W/T\le y)`$ after averaging over the possible final steps. Integration gives $`\mathbb EW\ge T\int_0^{1/2}(1-4y^2)\,dy=T/3`$, proving the first bound in (4). The case $`s=T`$ follows directly.

Finally, use independent copies $`Z,Z'`$ of the centered reflected variable. Under the probability law with weight $`(Z-Z')^2/(2\sigma^2)`$, the mean of $`Z+Z'`$ is $`\kappa_3/\sigma^2`$. Thus Jensen's inequality gives
```math
 k''(t)=\frac{\mathbb E[(Z-Z')^2e^{t(Z+Z')}]}{2e^{2k(t)}}
 \ge \sigma^2\exp(t\kappa_3/\sigma^2-2k(t)).
```
The exponent is concave and therefore bounded below on $`[0,T]`$ by the smaller endpoint value. This proves (4).

## Consequences for possible contacts

Let $`f`$ be the density of $`Y_a`$. If $`f`$ is globally log-concave and $`(\log f)'(y)=s>0`$, the density proportional to $`e^{-sx}f(x)`$ has mode $`y`$, mean $`-k'(s)`$ and variance $`k''(s)`$. Hence
```math
 |y+k'(s)|^2\le 3k''(s)<3/s .
```
Indeed a unimodal density with mode $`y`$ is a mixture of uniform laws on intervals with endpoint $`y`$, by integrating its superlevel sets and splitting each at $`y`$. If the signed lengths of these intervals have mixing law $`D`$, then the mean displacement is $`\mathbb E D/2`$ and the second moment about $`y`$ is $`\mathbb E D^2/3`$. Cauchy–Schwarz gives the claimed mean-mode bound.

At a [last Gaussian contact](gaussian-tilts.md#a-necessary-high-level-with-four-crossings) of $`f*\varphi_v`$ at $`y`$, with $`v>0`$ and positive score $`s`$, the variance restriction there gives the stronger localization
```math
 0<v< k''(s)\le \frac1s-\frac{2\Delta(s)+\Delta(s)^2}{s^2},
 \qquad |y+k'(s)+vs|^2\le3(k''(s)+v)<6/s.
```
For the second inequality apply the same mode bound after tilting the smoothed law by $`-s`$, which shifts the Gaussian mean by $`-vs`$. In the standardized left tilt the bounds thus confine the point and smoothing variance simultaneously. They leave open whether a contact can occur inside these bounds. In particular the transform inequality holds even for parameters above the [local threshold](beta-transition.md), so it does not by itself prove log-concavity of the original density.
