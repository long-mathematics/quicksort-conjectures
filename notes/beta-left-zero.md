# A uniform left-tail argument at the zero endpoint

**Research note · 8 December 2026.** Proposed proof awaiting independent review. We use the compact-tilt bounds of [the endpoint argument](beta-zero.md) and the notation of [the positive-parameter left-tail proof](beta-left-curvature.md), specialized to two equal parameters. Here $`Y_a=\mu X_a`$ for $`a>0`$ and $`Y_0`$ is its limiting law. Put $`Z=-Y_a`$, $`k(s)=\log\mathbb E e^{sZ}`$ and let $`g`$ denote the density of $`Z`$. The sign in the definition of $`Z`$ matters. We will prove, for **every joint limit** $`a\downarrow0,\ s\to\infty`$, that
```math
 sk''(s)\longrightarrow1,\qquad
 -(\log g)''(k'(s))\sim s .
```
In particular strict left-tail log-concavity of $`Y_a`$ has a common cutoff for $`0\le a\le A_{\max}`$ for any finite $`A_{\max}`$, by combining this with the positive-parameter result. The proof only requires $`0<a\le a_0`$ for a sufficiently small constant $`a_0`$, which may be decreased finitely many times.

Write $`\mu=\mathbb E H`$, $`\kappa=\mu/\log2`$, $`c_a=1/B(a,a)`$, $`d=\pi^2/6`$. Thus $`\mu/a\to d`$ and $`2c_a/a=1+O(a)`$. Positive constants below are uniform unless a dependence is indicated. We use $`\asymp`$ for two-sided bounds by fixed positive constants.

## 1. Growth and the original tilted Fourier bound

First,
```math
 k(s)=(1-\kappa)s\log s+O(s),\qquad
 k'(s)=(1-\kappa)\log s+O(1)\qquad(s\ge1).
```
For the lower bound compare $`k`$ from below with
```math
 (1-\kappa)s\log s-Ds+\log(1+Ls).
```
At a first contact for large $`s`$ the ratio in the split equation is bounded below by
```math
 \mathbb E\left[e^{-\mu s(1-H/\log2)}
 \left(1+\frac{L^2s^2}{1+Ls}U(1-U)\right)\right]
 \ \ge\ e^{-\mu s}+\frac{c L a s}{\sqrt{1+a s}} .
```
For the second term integrate over a central interval of length $`c'/\sqrt{1+as}`$ on which the density is at least $`c'' a`$ and the entropy deficit is quadratic. Take $`L\ge1`$ large enough that this exceeds one for all $`s\ge1`$, then $`D`$ large for the initial interval.

For the upper bound use $`(1-\kappa)s\log s+Ds`$ above one. If both arguments exceed one the comparison ratio is at most $`e^{-\mu s(1-H/\log2)}`$. This factor alone has expectation below one by at least $`c\min(as,1)`$, using a fixed neighborhood of the endpoints. If one argument $`r`$ is below one, there is an extra factor at most $`e^{r\log(1/r)}`$ after choosing $`D`$ to cover $`k(r)\le Dr`$ there. For large $`s`$ the entropy on that event is small and the integrated excess is at most $`C a e^{-c as}`$ by using the density bound $`C a r^{a-1}`$ and integrating $`r\log(1/r)`$. This is strictly less than the saving for all sufficiently large $`s`$. Increasing $`D`$ on the initial compact interval excludes first contact. Secant bounds for the convex $`k`$ give the derivative estimate.

Under tilt $`e^{sZ-k(s)}`$ put $`v=s\min(U,1-U)`$. On $`v<1`$ the split multiplier relative to the original beta law is at most
```math
 \exp[-\mu s+\kappa v\log s+C v(1+|\log v|)].
```
Indeed integrate the estimate for $`k'`$ from $`s-v`$ to $`s`$ and use $`sH\le v(\log s-\log v+1)`$. The original density there is $`2c_a s^{-a} v^{a-1}(1-v/s)^{a-1}`$. Integrating, using $`(1-v/s)^{a-1}\le e^{2v/s}`$ and $`a\int_0^1 v^{a-1}e^{C v(1+|\log v|)}dv=1+O(a)`$, gives
```math
 \Pr_s(v<1)\le\exp[-\mu s+O(a\log s)+O(a)]\le e^{-c as}.
```
Also the tilted density on $`v<1`$ is at most $`C a v^{a-1}`$ for large $`s`$.

The bound (3) in [the positive-parameter proof](beta-left-curvature.md) now holds with common constants. Here are the details needed when the probability of a genuine split tends to zero. Write $`D_1(z)=\min(z^2,|z|)`$, $`D_2(z)=\min(z^2,1)`$ and $`\phi_s(y)=\mathbb E e^{(s+iy)Z-k(s)}`$. Seek
```math
 |\phi_s(sz)|\le\exp[-b sD_1(z)-b' D_2(z)]\qquad(s\ge1).
```
Start on any sufficiently large fixed compact interval $`[1,S]`$ using the uniform compact-tilt bounds, positive variance and strict characteristic gap including the endpoint. At a first later contact for fixed $`z\ne0`$ the larger child supplies one copy of the $`b'`$ factor. When $`v\ge1`$ the second copy saves at least $`c\min(as,1)D_2(z)`$ after averaging, once $`b'>0`$ is fixed. When $`v<1`$ the only loss is from $`|\phi_v(vz)|e^{bvD_1(z)}`$. For $`|z|\le1`$ its integrated excess over one is $`O(abz^2)`$. For $`|z|>1`$ only $`v|z|\le C_0`$ can contribute by compact-tilt exponential decay, for $`b`$ small. The excess is at most
```math
 C a b |z|\int_0^{\min(1,C_0/|z|)}v^a\,dv=O(ab).
```
Taking $`b`$ smaller excludes contact. In particular the characteristic functions of $`\sqrt s(Z-k'(s))`$ under the tilt are bounded by $`e^{-b\min(y^2,|y|)}`$.

## 2. The dual measure away from zero

Set
```math
 A(x)=x^{a-1}e^{k(x)-x\log x},\quad
 W(z)=\int_0^\infty A(x)e^{zx}\,dx,\quad
 B(z)=\int_1^\infty A(x)e^{zx}\,dx,\quad L=W-B .
```
Here $`B(z)`$ is a transform, distinct from the two-argument beta function. For fixed $`a>0`$ these are entire by the growth estimate. The exact identity is
```math
 x^a e^{\mu x} A(x)=c_a(A*A)(x).
```
For bounded real $`p`$ and $`z=p+iy`$, $`|y|\le1`$, one has $`L(z)=1/a+O(1)`$ and all its fixed positive derivatives are bounded. This follows from $`A(x)=x^{a-1}(1+O(x(1+|\log x|)))`$ on $`(0,1)`$.

Truncating the convolution to $`x\ge1`$ removes the singular product of the two endpoint masses. In detail, write $`A_{<}=A\mathbf1_{(0,1)}`$ and
```math
 J(z)=c_a\int_1^2 e^{zx}(A_{<}*A_{<})(x)\,dx.
```
Then $`J`$ and all fixed derivatives are $`O(a)`$. To see this, in the double integral with both summands below one and sum at least one, if the smaller variable is $`r\le1/2`$ the other ranges over a set of length $`r`$ away from zero. For $`p`$ bounded, put $`M=B(p)`$. Integration of the identity gives
```math
 \int_1^\infty (x^a e^{\mu x}-1)A(x)e^{px}\,dx
 =c_a M^2+(2c_aL(p)-1)M+J(p).
```
The factor on the left dominates $`\mu x`$. Multiplying the integrands in this identity before integration by successive powers of $`x`$ (or differentiating in $`p`$) gives by induction
```math
 B^{(j)}(p)\le C_j(1+M)^{j+1},\qquad j\ge1 .
```
Indeed every product on the right at derivative order $`j-1`$ is $`O_j(a(1+M)^{j+1})`$ by the earlier bounds.

Fix $`K_0<\infty`$. With $`M\to\infty`$ and $`aM\le K_0`$, all the following estimates hold uniformly on bounded $`p`$-intervals. The inverse $`p=B^{-1}(M)`$ is itself bounded in this range. A sufficiently negative $`p`$ bounds $`B(p)`$ by the growth estimate, while a sufficiently large fixed $`p`$ gives $`B(p)>M`$ by integrating on $`[M,2M]`$ and using $`\kappa\log(2M)=O(1)`$. For $`z=p+iy`$, $`|y|\le1`$, we have
```math
 B(z)=B(z-\mu)+c_a B(z-\mu)^2+E(z),\qquad
 |E^{(j)}(z)|\le C a M^{j+1}\log M\quad(j=0,1).
 \tag{A}
```
In fact
```math
 E(z)=(2c_aL(z-\mu)-1)B(z-\mu)+J(z-\mu)
 -\int_1^\infty(x^a-1)A(x)e^{zx}\,dx .
```
For the last integral use $`x^a-1\le a x^a\log x`$, $`M^a=O(1)`$ and $`x^a\le C(1+x/M)`$ for $`a\le1`$, then use $`\log x\le\log M+x/M`$. Thus $`x^a\log x\le C(1+x/M)(\log M+x/M)`$ and the established bounds through the third moment suffice even after one differentiation.

Writing $`M_-=B(p-\mu)`$, the same identity with the nonpositive last term discarded gives
```math
 M\le(1+Ca)M_-+c_a M_-^2+Ca .
```
Thus $`M_-\asymp M`$ and
```math
 M-M_-\asymp a M^2,\qquad B'(p)\asymp M^2 .
```
For the second estimate use the backward difference quotient and convexity for the lower bound. If $`aM\to0`$, then $`M_-/M\to1`$ and the bound on $`B''`$ gives
```math
 B'(p)/M^2\longrightarrow 1/(2d).
```

## 3. Local limits on the moderate scale

Let $`Q_p`$ be the law of $`x/M`$ under density $`A(x)e^{px}\mathbf1_{x\ge1}/M`$. Its density is
```math
 h_p(u)=A(Mu)e^{pMu}\mathbf1_{Mu\ge1}.
```
All fixed positive integer moments are bounded. If $`aM\to0`$ then $`Q_p`$ converges to the exponential law of rate $`2d`$. Indeed its Laplace transform at $`r\ge0`$ is $`B(p-r/M)/M`$. Integrate the estimate for $`B'/B^2`$ over this interval. The bound $`B'\le C B^2`$ while $`B`$ is large shows throughout that $`B\ge c_r M`$. The limiting transform is therefore $`(1+r/(2d))^{-1}`$.

For $`aM\le K_0`$ we need a bound at growing frequencies. We claim that for $`|u|\le M^{2/3}`$,
```math
 \frac{|B'(p+iu/M)|}{M^2}
 \le C\left((1+|u|)^{-3/2}+\frac{\log M}{M}\right).
 \tag{B}
```
Here are details to justify uniformity in the number of steps of length $`\mu`$, which may diverge arbitrarily fast. Take $`y=|u|/M`$ and initially assume $`|u|`$ exceeds a sufficiently large constant. Fix a small $`\epsilon>0`$. Choose $`r`$ large, then the lower cutoff on $`|u|`$ much larger than $`r`$. Step backwards from $`p`$ on the grid of spacing $`\mu`$ until $`B(q)\le r/y`$ for the first time. All grid points stay in a common bounded interval. Indeed $`q+\mu`$ lies between the bounded inverse of $`r/y`$ and $`p`$, so $`q`$ is bounded as well. At that point $`r/(2y)\le B(q)\le r/y`$ because the upper recurrence for $`M`$ bounds the next value by $`(1+Ca)B(q)+c_a B(q)^2+Ca`$ and $`a r/y\le K_0 r/|u|`$ is small. At this step $`B(q)\to\infty`$ since $`y\le M^{-1/3}`$.

We can arrange $`|B(q+iy)|\le\epsilon B(q)`$. Indeed the exponential limit implies uniform convergence of characteristic functions on the fixed compact frequency interval $`[r/2,r]`$ as $`B(q)\to\infty`$ and $`aB(q)\to0`$. Choose $`r`$ with the limiting modulus below $`\epsilon/2`$ there, then require $`B(q)`$ sufficiently large and $`a B(q)`$ sufficiently small. The latter requirement is met by the cutoff on $`|u|`$. This proves the seed without assuming $`aM\to0`$.

Move forward from $`q`$ to $`p`$. At each step write $`m`$ for the current real value of $`B`$ and $`m_+`$ for the next. By (A), $`m_+-m\ge c a m^2`$ and $`m_+\le C m`$. The bound $`|B(\cdot+iy)|\le\epsilon m`$ persists, because at the next step the upper bound is
```math
 \epsilon m+c_a\epsilon^2 m^2+O(a m\log m),
```
which is at most $`\epsilon m_+`$ after choosing $`\epsilon`$ small and then the starting size large. Differentiating (A), the corresponding absolute derivative $`b`$ satisfies
```math
 b_+\le(1+2c_a\epsilon m)b+C a m^2\log m
 \le (m_+/m)^{1/2}b+C a m^2\log m.
```
The last bound follows from $`m_+/m-1\ge c a m`$ and its bounded upper ratio. Divide by $`\sqrt{m_+}`$ and sum. Since $`a m^{3/2}\le C (m_+-m)/\sqrt m`$ and consecutive ratios are bounded, the sum of errors is $`O(\sqrt M\log M)`$. The initial derivative is $`O((r/y)^2)`$, so we conclude
```math
 |B'(p+iy)|\le C\sqrt M\left((r/y)^{3/2}+\sqrt M\log M\right).
```
This proves (B) for large $`|u|`$, and the real moment estimate covers the bounded range.

Pass to any subsequence with $`aM\to l\in[0,K_0]`$ and $`Q_p`$ weakly convergent to a probability measure $`Q`$. The size-weighted measures $`u Q_p(du)`$ converge weakly as well by the moment bounds. By (B) their limiting Fourier transform is integrable. Hence the limit has a continuous density $`g_1`$ and $`Q`$ has continuous density $`h(u)=g_1(u)/u`$ for $`u>0`$. We claim that
```math
 h_p\longrightarrow h\quad\text{locally uniformly on }(0,\infty),
 \qquad \sup_{u\ge\delta}h_p(u)\le C_\delta\quad(\delta>0).
 \tag{C}
```
To check this, convolve $`uQ_p(du)`$ with a centered Gaussian of standard deviation $`M^{-3/5}`$. The resulting densities converge uniformly to $`g_1`$ on the line. Indeed the transform up to $`M^{2/3}`$ is controlled by (B), with integrated error $`O(M^{-1/3}\log M)`$, and the Gaussian suppresses the rest using the bounded first moment. On $`u\ge\delta/2`$ the density $`g_{1,p}(u)=u h_p(u)`$ satisfies
```math
 (\log g_{1,p})''(u)=M^2 k''(Mu)-M/u-a/u^2\ge-C_\delta M.
```
Consequently $`g_{1,p}(u+r)e^{C_\delta M r^2/2}`$ is convex in $`r`$ near zero. Jensen on $`|r|\le M^{-3/5}`$ and the Gaussian lower bound there give a uniform upper bound for $`g_{1,p}(u)`$ on $`u\ge\delta`$. The same convexity and interior secant bounds on intervals of radius $`M^{-1/2}`$ give a Lipschitz bound $`O_\delta(\sqrt M)`$ on $`u\ge\delta`$ (start with a slightly smaller $`\delta`$). Thus replacing $`g_{1,p}`$ by the mollification costs $`O_\delta(M^{-1/10})+o(1)`$ there, with the distant part controlled by total mass. This proves (C).

The limiting density is strictly positive for $`u>0`$. This is already known for $`l=0`$. For $`l>0`$ write $`P(r)=\int e^{-ru}Q(du)`$. Applying (A) at $`p-r/M`$ gives
```math
 P(r)=P(r+dl)+\tfrac l2 P(r+dl)^2.
```
Here the lower bound $`B(p-r/M)\ge c_r M`$ applies as before. Letting $`r\to\infty`$ excludes an atom at zero. The successive values $`P(jdl)`$ decay no faster than a constant times $`1/(j+1)`$ since the successive increments of their reciprocals are at most $`l/2`$. Therefore zero lies in the support. The transform identity says that
```math
 (1-e^{-dl u})Q(du)=\tfrac l2 e^{-dl u}(Q*Q)(du).
```
The positive part of the support is closed under addition and has points arbitrarily near zero, hence its closure contains the whole positive axis. The positivity set of $`h`$ is open dense there. For a fixed $`u>0`$ there is an interval inside $`(0,u)`$ on which both $`h(v)`$ and $`h(u-v)`$ are bounded below by a positive constant. The convolution is thus bounded below on a neighborhood of $`u`$, so the identity and continuity imply $`h(u)>0`$.

In particular along any sequence $`s\to\infty`$ with $`as`$ bounded, choose $`B(p)=M=s`$. By (C) and positivity, for bounded real $`z`$,
```math
 \log\frac{A(s+z\sqrt s)e^{p(s+z\sqrt s)}}{A(s)e^{ps}}=o(1).
 \tag{D}
```
This follows by the subsequence argument above and is uniform on compact $`z`$-sets.

## 4. Crossing to the large scale

It remains to prove (D) for $`as\to\infty`$ with $`a\to0`$, with a suitable choice of $`p`$. This time retain the full dual law $`S_p`$ with density $`A(x)e^{px}/W(p)`$. Choose a large fixed $`K_0`$ and a starting point $`p_\star`$ by $`B(p_\star)=K_0/a`$. Take $`p=p_\star+\theta\mu`$ with $`0\le\theta\le1`$, and set
```math
 N=2^n,\quad p_n=p+n\mu,\quad W_n=W(p_n),\qquad
 T_n=aS_{p_n}/N,\quad m_n=\mathbb E T_n,\quad v_n=\operatorname{Var}(T_n).
```
All estimates are uniform in $`\theta`$. At the start $`K_0/a\le B(p)\le C(K_0+K_0^2)/a`$ by the upper recurrence and monotonicity. Thus we may apply the moderate-scale estimates with a larger fixed bound. In particular $`m_0\le C(1+K_0)^2`$ for small enough $`a`$ with an absolute constant. To see the dependence on $`K_0`$, the same bounded interval for the inverse and its shift works for every fixed $`K_0`$ once $`a`$ is sufficiently small, by $`\kappa\log(2K_0/a)\to0`$. The first moment estimate $`B'(p)\le C(1+B(p))^2`$ then applies.

Recall the exact identity from the positive-parameter proof. Weighting $`T_n`$ by $`x^a`$ and renormalizing gives the law of the average $`D_n`$ of two independent copies of $`T_{n-1}`$. In particular $`m_n\le m_{n-1}`$ by the covariance with the increasing power. Also
```math
 W_n\mathbb E S_{p_n}^a=c_a W_{n-1}^2.
```
We have $`\mathbb E S_{p_n}^a\ge\Pr(S_{p_n}\ge1)\ge c>0`$ by stochastic increase in the tilt and the starting bound. By Jensen it is at most $`(Nm_0/a)^a`$ for $`a<1`$. Taking logarithms in the last identity gives
```math
 c N\le\log(a W_n)\le C N .
```
Indeed the increments of $`2^{-n}\log(aW_n)`$ have the form $`2^{-n}[\log(c_a/a)-\log\mathbb E S_{p_n}^a]`$. The total possible decrease is bounded independently of large fixed $`K_0`$ for all sufficiently small $`a`$ since $`a\log((1+K_0)^2/a)`$ is then bounded and $`\sum n2^{-n}<\infty`$. Start with $`\log(aW_0)\ge\log K_0`$ larger than this bound.

There are fixed $`0<l<u`$ with exponentially small probability and all fixed positive moments outside $`[l,u]`$ for $`T_n`$, with errors $`O_j(e^{-c' N})`$ for large $`n`$. Indeed the upper tail follows by tilting forward by $`\mu`$, using $`W_{n+1}/W_n\le e^{C'N}`$ and $`\mu/a\ge c''>0`$. For the lower tail tilt back by $`r\mu`$ with a fixed integer $`r`$ so large that $`C2^{-r}<c/2`$. Then $`W_{n-r}/W_n\le e^{-cN/2}`$ and one can choose $`l`$ small enough. In particular $`m_n`$ stays in a fixed compact subinterval of $`(0,\infty)`$ for large $`n`$. The same tail estimates hold for $`D_n`$ by independence.

On $`[l,u]`$ the weight from $`D_n`$ to $`T_n`$ is $`w_n(x)=(\mathbb E T_n^a)x^{-a}`$. It is bounded by $`(u/l)^a+O(e^{-c'N})`$ and uniformly Lipschitz there. Decrease the upper bound on $`a`$ so that $`w_n\le 1.1`$ there for all sufficiently large $`n`$. As in the positive-parameter proof, extend by constants outside the interval, with exponentially small errors in expectations of functions bounded by fixed polynomials. We may widen $`[l,u]`$ before this choice to keep the means uniformly in its interior.

We spell out the resulting moment bounds, since the positive-parameter covariance bound degenerates here. Centering initially at $`m=m_{n-1}`$ gives $`v_n\le 1.1v_{n-1}/2+O(e^{-c'N})`$. Thus $`v_n=O((0.6)^n)`$. Subtracting $`w_n(m)`$ in the mean, and using normalization in the variance as in (11) of the positive-parameter proof, gives
```math
 |m_n-m|\le C v_{n-1}+O(e^{-c'N}),\qquad
 |v_n-v_{n-1}/2|\le C\mathbb E|T_{n-1}-m|^3+O(e^{-c'N}).
```
For each integer $`k\ge2`$ let $`F_n=\mathbb E|T_n-m_n|^{2k}`$. Expanding the power of an average of two centered independent copies, the single-index terms contribute $`2^{1-2k}F_{n-1}`$. The mixed terms contribute at most $`\epsilon F_{n-1}+C_{\epsilon,k}v_{n-1}^k`$ by interpolation and Young's inequality as in (12) of that proof. Recenter with $`|x+y|^{2k}\le1.1|x|^{2k}+C_k|y|^{2k}`$. Since $`1.1^2\,2^{1-2k}<2^{-k}`$ we get
```math
 F_n\le\theta_k F_{n-1}+C_k v_{n-1}^k+O_k(e^{-c'N}),\qquad\theta_k<2^{-k}.
```
First $`F_n=O_k((0.6)^{kn})`$. The third absolute moment is therefore $`O((0.6)^{3n/2})`$ and $`(0.6)^{3/2}<1/2`$. The variance comparison now gives $`v_n=O(1/N)`$ and then $`F_n=O_k(N^{-k})`$ for every fixed $`k`$. Consequently
```math
 V_n=N v_n=O(1),\qquad V_n-V_{n-1}=O(N^{-1/2}),\qquad m_n-m_{n-1}=O(1/N).
```

## 5. A local limit for the full dual law

For $`Z_n=\sqrt N(T_n-m_n)`$ let $`h_n`$ denote its density and $`\chi_n`$ its characteristic function. We need bounds independent of $`a`$ even when it is much smaller than $`1/N`$. The elementary convexity estimate on the original scale would lose a factor $`1/a`$ here.

For each fixed $`\delta>0`$ there is a finite $`P`$ such that
```math
 \sup_{m_n+z/\sqrt N\ge\delta} h_n(z)\le C_\delta N^P .
 \tag{E}
```
For $`n=0`$ this follows from (C) since $`aB(p)`$ is bounded above and away from zero and the lower truncation does not affect $`T_0\ge\delta`$ for small enough $`a`$. Explicitly, for $`T_0=m_0+z\ge\delta>a`$,
```math
 h_0(z)=\frac{1}{aW(p)}\,h_p\left(\frac{m_0+z}{aB(p)}\right).
```
For a convolution giving an average at least $`\delta`$ one input is at least $`\delta`$. Bound that density by its previous supremum and integrate the other. The scaling costs only a constant and the exact weight $`w_n`$ is uniformly bounded for $`x\ge\delta`$ by Jensen and $`m_n\le m_0`$. This proves (E) by iteration. In the rest of the proof fix $`0<\delta<l`$ much smaller than the common lower mean bound and use a common $`P`$, enlarged if needed.

In particular $`V_n\ge c N^{-2P}`$ for large $`n`$ by considering an interval around zero of radius $`c' N^{-P}`$. There is a stronger lower bound. On $`|x-m_{n-1}|\le N^{-1/4}`$ one has
```math
 |w_n(x)-1|\le C N^{-1/4},
```
by normalization, Lipschitz continuity and $`v_{n-1}=O(1/N)`$. The complement for $`D_n`$ has probability and any fixed polynomial moments $`O_L(N^{-L})`$ for every fixed $`L`$ by the high moment bounds. Comparing independent pairs under the two laws and using the squared-difference formula for variance gives
```math
 V_n\ge(1-CN^{-1/4})V_{n-1}-C_L N^{-L}.
```
Taking $`L>2P+1`$ and using the polynomial lower bound absorbs the additive error into a summable relative error. Thus $`V_n\ge c_0>0`$ for all sufficiently large $`n`$ uniformly.

The same comparison gives, with $`\Delta_n(y)=1-|\chi_n(y)|^2`$,
```math
 \begin{aligned}
 \Delta_n(y)&\ge(1-CN^{-1/4})\left(1-|\chi_{n-1}(y/\sqrt2)|^4\right)-C_L N^{-L},\\
 \chi_n(y)&=\chi_{n-1}(y/\sqrt2)^2+O((1+|y|)N^{-1/2}),\\
 |\chi_n(y)|&\le|\chi_{n-1}(y/\sqrt2)|^2+C N^{-1/2}.
 \end{aligned}
 \tag{F}
```
For the first line integrate $`1-\cos(y(z-z'))`$ against the two independent copies. The other two lines follow from the total variation estimate $`O(N^{-1/2})`$ by the same Lipschitz bound and normalization. The centering shift costs $`O(|y|/\sqrt N)`$ only in the second line.

The middle line proves $`\chi_n(y)=e^{-V_n y^2/2}+o(1)`$ uniformly on compact frequency intervals. Indeed iterate a fixed $`r`$ steps, use the bounded centered third moments for the resulting $`2^r`$-th power at argument $`y/2^{r/2}`$ and $`V_{n-r}-V_n=o(1)`$, then let $`r\to\infty`$. In particular there is a uniform gap below one in modulus on $`1\le|y|\le\sqrt2`$.

To obtain a gap for all $`|y|\ge1`$, first note $`\Delta_n(y)\ge c N^{-2P}`$ on this range. Indeed a fixed central interval has mass at least $`3/4`$ by the variance upper bound. Within it the set where $`y z`$ is within $`\epsilon`$ modulo $`2\pi`$ of any fixed phase has length $`O(\epsilon)`$ uniformly for $`|y|\ge1`$. Take $`\epsilon=c' N^{-P}`$ in (E) and use the phase of $`\chi_n(y)`$ to bound $`1-|\chi_n(y)|`$ from below. Choose $`L>2P+1`$ in (F) and then a sufficiently late fixed starting index. The first line propagates a common positive gap for $`\Delta_n`$ on $`|y|\ge1`$. Explicitly, if $`u=\Delta_{n-1}(y/\sqrt2)`$ then $`1-|\chi_{n-1}(y/\sqrt2)|^4=2u-u^2`$. For $`|y|\ge\sqrt2`$ the errors can be bounded by $`u/4`$ using the polynomial lower bound. When $`u\le1/2`$ this increases the gap, and when $`u>1/2`$ it leaves a fixed gap. The compact band covers the rest.

Thus the last line of (F) gives, for $`|y|\ge\sqrt2`$ and large $`n`$, an upper bound $`\rho|\chi_{n-1}(y/\sqrt2)|+C N^{-1/2}`$ with some $`\rho<1`$. Fix $`0<\gamma<1`$ such that $`\rho\,2^{\gamma/2}<1`$. Induction gives
```math
 |\chi_n(y)|\le C\left((1+|y|)^{-\gamma}+N^{-\gamma/2}\right).
 \tag{G}
```
The compact band and the initial step are covered by increasing $`C`$.

We now show, locally uniformly for bounded $`z`$,
```math
 h_n(z)=\varphi_{V_n}(z)+o(1),
 \tag{H}
```
where $`\varphi_v`$ denotes the centered Gaussian density of variance $`v`$. Choose a fixed $`r`$ so large that $`m=2^r`$ satisfies $`\gamma m>1`$ and $`\gamma(m-2)/2>P`$. Let $`j=n-r`$ and truncate the density $`h_j`$ to $`|T_j-m_j|\le (2^j)^{-1/4}`$ without renormalizing. Denote its Fourier transform by $`\xi_j`$. The discarded mass is $`O_L((2^j)^{-L})`$ for every fixed $`L`$, so (G) holds for $`\xi_j`$ and the compact Gaussian approximation is unchanged. Moreover
```math
 \int_{\mathbb R}|\xi_j(y)|^2\,dy\le C (2^j)^P
```
by (E) and Plancherel. For $`|y|>\sqrt{2^j}`$ the integral of $`|\xi_j|^m`$ is at most $`C_m(2^j)^{P-\gamma(m-2)/2}=o(1)`$. On the remaining interval (G) gives the integrable majorant $`C_m(1+|y|)^{-\gamma m}`$. Fourier inversion therefore gives the normal density of variance $`V_j`$ with error $`o(1)`$ uniformly on the line for the sum of $`m`$ independent truncated $`Z_j`$ divided by $`\sqrt m`$ (that is, the convolution of their subprobability measures). Equivalently the centered, rescaled average of the $`T_j`$ at level $`n`$ has the required approximation, since $`\sqrt N(m_j-m_n)=O_r(N^{-1/2})`$ and $`V_j-V_n=o(1)`$.

On the retained event every intermediate average is within $`O_r(N^{-1/4})`$ of its corresponding mean, so all the weights $`w_i`$ at the finitely many internal vertices have product $`1+O_r(N^{-1/4})`$. This changes the density just obtained by $`o(1)`$ on compact sets. To bound the missing part despite possible singular weights near zero, proceed up the fixed tree. At every level the weighted submeasure with at least one discarded descendant is a nonnegative measure of mass $`O_{r,L}(N^{-L})`$ for every $`L`$. This follows inductively by using the bounded weight above $`\delta`$ and the exponentially small probability below $`\delta`$ under the **full output law**. At the final convolution the target $`T_n=m_n+z/\sqrt N`$ exceeds $`2\delta`$ for bounded $`z`$. Designate one child with discarded descendants. If the other child is at least $`\delta`$, bound its density by (E) and integrate the small mass of the designated submeasure. If the other child is below $`\delta`$, its full probability is exponentially small and the designated child is above $`\delta`$, where its density is bounded by (E). The last weight is bounded at the target and the normalization of the convolution of the centered variables costs only a constant. This proves (H). All density comparisons here may first be read almost everywhere. Continuity of the full and truncated convolution densities gives the same bounds at the evaluation points.

## 6. Matching and inversion

For $`as\to\infty`$ choose $`p_n`$ with $`\mathbb E S_{p_n}=s`$. Such a tilt exists because the mean is strictly increasing and unbounded for each fixed $`a>0`$. It exceeds the starting tilt since the starting mean is $`O(1/a)`$. Write it as $`p_\star+(n+\theta)\mu`$ as in Section 4. Necessarily $`n\to\infty`$ because $`a s=Nm_n`$ with $`m_n\le C`$. A change of $`z\sqrt s`$ in the argument of the density of $`S_{p_n}`$ moves the centered $`Z_n`$ coordinate by $`z a\sqrt s/\sqrt N=z\sqrt{a m_n}=o(1)`$ for bounded $`z`$. Therefore (H) and the two-sided bounds on $`V_n`$ prove (D) with $`p_n`$ in place of $`p`$.

We have established (D) on every joint sequence with $`a\to0`$ and $`s\to\infty`$, after taking subsequences according as $`as`$ stays bounded or tends to infinity. Set $`x=\log s+1-p`$ using the suitable tilt from (D). Expanding $`\log A`$ there gives
```math
 k(s+z\sqrt s)-k(s)-z\sqrt s\,x=z^2/2+o(1).
```
This is the log moment generating function of $`\sqrt s(Z-x)`$ under tilt $`s`$. Thus the latter variable converges in law and all moments to a standard normal by the same uniform integrability argument as in the positive-parameter proof. In particular $`sk''(s)\to1`$ and $`\sqrt s(k'(s)-x)\to0`$. Centering instead at $`k'(s)`$ and applying the Fourier bound in Section 1 gives uniform Gaussian convergence of the densities and each fixed derivative. Undoing the tilt proves
```math
 -(\log g)''(k'(s))\sim s .
```
Since $`k'(s)=(1-\kappa)\log s+O(1)`$ and the compact-tilt bounds are uniform, there is a common $`x_0>0`$ such that $`(\log g)''(x)<0`$ for $`x\ge x_0`$ for all sufficiently small $`a>0`$. Indeed a countersequence would have $`s\to\infty`$ and either a positive parameter limit covered by the earlier result or parameter limit zero as above. For the endpoint itself, convergence of tilted moments on compact tilt intervals and positivity and derivative convergence of the densities allow passage to $`a=0`$ at each fixed large $`s`$. Equivalently take a diagonal sequence approximating each such evaluation. This gives $`s k_0''(s)\to1`$ and $`-(\log g_0)''(k_0'(s))\sim s`$ as well.

In terms of the density of $`Y_a`$, the common cutoff is on the **left**, at $`-x_0`$, and includes $`a=0`$ after increasing $`x_0`$ if needed. For the unscaled $`X_a`$ at positive parameters this gives a cutoff $`-x_0/\mu`$, which depends on $`a`$. No common cutoff in the $`X_a`$ scale near zero is asserted.
