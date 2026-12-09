# The number of peaks under Dirichlet concentration

Let $`m\ge2`$ be the number of children. Suppose the split vector has Dirichlet parameters $`\alpha_1,\ldots,\alpha_m`$ with sum $`N\to\infty`$ and
```math
 (\alpha_i-N/m)/\sqrt N\longrightarrow h_i,\qquad
 \lambda=m\sum_{i=1}^m h_i^2 .
```
Write $`H=-\sum_i U_i\log U_i`$, $`\mu=\mathbb E H`$, and let $`X`$ be the centered finite-variance entropy fixed point $`X\stackrel d=1-H/\mu+\sum_iU_i X_i`$. The independent child copies are independent of their parent split.

* The density of the limit of $`2N\mu X`$ has **exactly one critical point** for every $`m`$ and every $`\lambda\ge0`$. Its second derivative there is strictly negative.
* For $`m\ge3`$ the limiting log density has **strictly negative second derivative everywhere**. For $`m=2`$ a [certified spatial witness](asymmetric-beta-concentration.md#checking-the-witness-by-tilted-fourier-inversion) gives positive log curvature for $`0\le\lambda\le0.47`$. All these binary limits still have a single peak. For binary limits with $`\lambda\ge4096`$ the log curvature is strictly negative everywhere.
* On any fixed closed interval containing the limiting mode in its interior, the finite-parameter density in the $`2N\mu X`$ coordinate eventually has exactly one critical point. For $`m\ge3`$ its log curvature is eventually negative on every fixed compact interval. A peak or a curvature witness escaping to infinity requires a separate tail argument.

## The limiting law

Put $`\nu=m-1`$. Let $`Q_{ji}`$ be independent noncentral chi-squares with $`\nu`$ degrees of freedom and noncentrality $`\lambda`$, and let $`Q^\circ_{ji}=Q_{ji}-\nu-\lambda`$. The limit is
```math
 W_{m,\lambda}=\sum_{j\ge0}m^{-j}\sum_{i=1}^{m^j}Q^\circ_{ji}.
```
The level variances are $`m^{-j}(2\nu+4\lambda)`$, so the sum converges in mean square. For $`m=2`$ it agrees with the [binary concentration limit](asymmetric-beta-concentration.md#a-noncentral-chi-square-family-at-the-intermediate-scale).

Here are details for arbitrary $`m`$. With $`p_i=\alpha_i/N`$ and $`v_i=1/m`$, the normalized independent-gamma representation gives $`\sqrt{mN}(U-p)\Rightarrow Z`$, a standard normal on $`\{z:\sum_i z_i=0\}`$. Indeed, the centered independent gamma variables divided by $`\sqrt N`$ converge jointly to independent normals of variance $`1/m`$ by expanding their moment generating functions. Dividing by their sum and linearizing gives the orthogonal projection onto that hyperplane after rescaling. All fixed absolute moments of $`\sqrt N(U_i-v_i)`$ stay bounded. To see this, each coordinate is beta, and integration by parts for $`D=\sqrt N(U_i-p_i)`$ gives $`\mathbb E D^{2k}=(2k-1)\mathbb E[U_i(1-U_i)D^{2k-2}]`$ for $`k\ge1`$.

The function $`u\log u`$ has second derivative $`m`$ at $`1/m`$. Its quadratic Taylor remainder divided by $`(u-1/m)^2`$ is bounded on $`[0,1]`$ and tends to zero at $`1/m`$. Taylor expansion on the simplex and the moment bounds therefore give
```math
 2N(\log m-H)\Rightarrow\|Z+\sqrt m\,h\|^2
```
with convergence of its first and second moments. The scaled centered toll $`2N(\mu-H)`$ converges to $`Q^\circ`$. For any fixed tree depth the tolls and weights converge jointly, using independence across nodes and $`U_i\to1/m`$ in probability. The variance of the truncated tail beyond level $`J-1`$ is $`\mathrm{Var}(2N(\mu-H))q^J/(1-q)`$, where $`q=\mathbb E\sum_i U_i^2\to1/m`$. Truncating and letting $`J\to\infty`$ proves the distributional limit.

The limit has an analytic density. The absolute value of its characteristic function at $`t`$ is at most $`(1+4t^2/m^{2j})^{-\nu m^j/4}`$ from the central factor of any one level. Choose $`|t|/m<m^j\le |t|`$ for $`|t|\ge1`$ to get exponential decay. This remains true on deleting finitely many independent exponential summands from the central gamma factors, because the high levels are intact. The finite-parameter characteristic functions converge uniformly on bounded frequency intervals. Their limit has modulus strictly below one away from zero, and with probability tending to one all split fractions exceed $`1/(2m)`$. The [Fourier contraction for conservative splits](split-shape.md#analyticity-and-strict-positivity), at zero tilt, gives a common exponential bound beyond a fixed frequency. Inversion gives uniform convergence of the densities and of every fixed spatial derivative.

## Binary splits

Use the compensated Lévy exponent $`\int_0^\infty(e^{itx}-1-itx)k_\lambda(x)\,dx/x`$. From the central gamma and compound Poisson exponential factors of the [binary transform](asymmetric-beta-concentration.md#a-noncentral-chi-square-family-at-the-intermediate-scale),
```math
 k_\lambda(x)=\tfrac12\sum_{j\ge0}2^j e^{-z_j}(1+\lambda z_j),
 \qquad z_j=2^{j-1}x .
```
Summation is justified by the finite sum of level variances and $`|e^{itx}-1-itx|\le t^2x^2/2`$. The series and its derivative converge locally uniformly on $`x>0`$. The central contribution decreases. The derivative of the coefficient of $`\lambda`$ has the sign of $`\sum_j4^j(1-z_j)e^{-z_j}`$.

This last sum is strictly negative. For $`z_0\ge1`$ each term is nonpositive and some are negative. Otherwise choose $`l`$ so that $`z=z_l\in[1,2)`$. The positive terms from $`j<l`$ sum to less than $`4^l/3`$. For $`1\le z\le3/2`$ the term at $`l+1`$ alone has magnitude at least $`4^l\,8e^{-3}>4^l/3`$. For $`3/2\le z<2`$ the three terms at $`l,l+1,l+2`$ have total magnitude at least
```math
 4^l\left(\tfrac12e^{-3/2}+12e^{-4}+112e^{-8}\right)>4^l/3.
```
These bounds use monotonicity of $`(u-1)e^{-u}`$ on either side of 2. The rational estimate $`e<11/4`$ gives $`e^{3/2}<5`$, $`e^3<24`$, $`e^4<58`$, $`e^8<3364`$, and $`1/10+12/58+112/3364>1/3`$.

For each $`0<c<1`$, scaling the law by $`c`$ replaces $`k_\lambda(x)`$ by $`k_\lambda(x/c)`$. Their nonnegative difference gives a Lévy measure, so the original law is the convolution of its $`c`$-scaled copy and an independent law. This proves self-decomposability. The same proof works after removing any finite collection of exponential summands from the central level gammas, provided the residual gamma shapes are nonnegative. Each remaining central contribution decreases, and the entire coefficient of $`\lambda`$ still decreases. All these laws are unimodal by [Makoto Yamazato, *Unimodality of infinitely divisible distribution functions of class L*, Ann. Probab. 6 (1978), 523–531](https://doi.org/10.1214/aop/1176995474).

For a simple mode, remove the two exponentials in the central gamma of shape 2 at level $`j=2`$. Translating puts the removed exponentials on $`[0,\infty)`$. The residual unimodal density $`g`$ is analytic, so it is strictly increasing up to its mode and strictly decreasing afterwards. For a one-sided exponential of rate $`r`$, put $`f(x)=\int_0^\infty r e^{-rz}g(x-z)\,dz`$. Then $`f'=r(g-f)>0`$ through the mode of $`g`$. Beyond that mode, $`e^{rx}(g-f)`$ strictly decreases, since its derivative is $`e^{rx}g'`$, and analytic strict decrease precludes a constant interval. It crosses zero exactly once, since $`f`$ is positive and tends to zero at $`+\infty`$. Thus $`f'`$ is strictly negative past its unique zero. After convolving with the second exponential, the same calculation locates the new mode $`s`$ strictly past the mode of $`f`$. For the resulting density $`F`$, differentiation gives $`F''(s)=r f'(s)<0`$. A translation preserves these conclusions.

## Three or more children

For $`\nu\ge2`$ the noncentral chi-square density is log-concave on its support. See [Yaming Yu, *The Shape of the Noncentral Chi-square Density* (2011)](https://arxiv.org/abs/1106.5241). One direct proof uses $`b=\nu/2`$ and $`F_b(z)=\sum_{k\ge0}z^k/[k!(b)_k]`$, where $`(b)_k`$ is the rising factorial. The density on $`x>0`$ is proportional to $`x^{b-1}e^{-x/2}F_b(\lambda x/4)`$. Under the probability on $`k`$ proportional to the summands, $`F_b'/F_b=\mathbb E[1/(b+k)]`$. Its derivative for $`z>0`$ equals $`z^{-1}\mathrm{Cov}(k,1/(b+k))<0`$. Thus all three log-density terms are concave, including the case $`\lambda=0`$ when the last term is constant.

Translations and positive scalings preserve log-concavity. Convolution preserves it by [Prékopa’s marginal theorem](https://acta.bibl.u-szeged.hu/14411/). The log-concavity inequality for interval probabilities passes to the weak limit at continuity sets, and shrinking equal-length intervals gives the inequality for the continuous limiting density. Hence $`W_{m,\lambda}`$ is log-concave. Its analytic density is positive everywhere since its positivity set is an interval and analyticity rules out an interval of zeros. To obtain strict pointwise curvature, split the root equation as $`W=A+B`$ with $`A`$ one scaled subtree and $`B`$ the sum of the centered root toll and all other subtrees. Their independent densities $`a,b`$ are log-concave and analytic. For $`b`$ analyticity follows from the intact characteristic function of a subtree. Both densities are positive on the whole line. Their scores $`r_a=(\log a)'`$, $`r_b=(\log b)'`$ are strictly decreasing in the sense that they take distinct values at any two ordered points. Indeed, equality of score values would make the score constant on an interval and analyticity would force an exponential density on the whole line.

Given $`W=x`$, the density of $`A`$ is proportional to $`a(y)b(x-y)`$. Integration by parts in the convolution gives
```math
 (\log f_W)''(x)=\mathrm{Cov}\big(r_a(A),r_b(x-A)\mid W=x\big)<0.
```
For the identity, $`f_W'=a'*b=a*b'`$ and $`f_W''=a'*b'`$. The derivatives are bounded by exponential Fourier decay and integrable by unimodality. The strict sign follows by taking a second independent draw from the conditional law. The two functions of $`A`$ are strictly monotone in opposite directions. In particular the unique mode is simple.

Finally, on a fixed closed interval about the mode, take a smaller neighborhood with strictly negative second derivative. On the two remaining compact pieces the first derivative is bounded away from zero with the appropriate signs. Uniform convergence of both derivatives proves the finite-parameter peak assertion. For $`m\ge3`$, positivity and strict negative log curvature on compacts give the curvature assertion by the same convergence.

## Binary global log-concavity at large noncentrality

For $`\lambda\ge4096`$, the binary limiting density has strictly negative log curvature on the entire real line. For every fixed $`\lambda>0`$ its log curvature is strictly negative in both sufficiently distant tails, uniformly when $`\lambda`$ stays in a compact subset of $`(0,\infty)`$. Together with the witness for $`0\le\lambda\le0.47`$, this gives both a failure range and a success range. The number and locations of transitions between them remain open.

Use an exponential tilt $`t<1/2`$, and put $`r=1/2-t`$, $`d_j=2^{j-1}`$, $`r_j=d_j-t=r+d_j-1/2`$. Under this tilt the central gamma at level $`j`$ has shape $`d_j`$ and rate $`r_j`$. The compound Poisson exponential at that level has intensity $`\lambda d_j^2/r_j`$ and jump rate $`r_j`$. Translations affect only the linear term of the transform. Write $`V`$ for the tilted variance, $`B=r\sqrt V`$ and $`\Lambda=\lambda\max(r,1/r)`$. The centered tilted characteristic function $`\psi`$ satisfies
```math
 V=\sum_j\left(\frac{d_j}{r_j^2}+\frac{2\lambda d_j^2}{r_j^3}\right),\qquad
 -\log|\psi(u)|=\sum_j\left[
 \frac{d_j}{2}\log(1+u^2/r_j^2)
 +\frac{\lambda d_j^2}{r_j}\frac{u^2}{r_j^2+u^2}\right].
```
If $`r\le1`$, the root gives $`B^2\ge\lambda/(2r)`$. For $`r\ge1`$ take $`j`$ with $`r\le d_j<2r`$. Writing $`w=d_j/r`$ and using $`r_j\le r+d_j`$ gives $`B^2\ge 2\lambda r w^2/(1+w)^3\ge\lambda r/4`$, since $`w^2/(1+w)^3`$ increases on $`[1,2]`$. Thus $`B\ge\sqrt\Lambda/2`$.

For $`|u|\le r`$, the displayed formula gives $`|\psi(u)|\le e^{-Vu^2/4}`$. Each gamma Lévy measure has third moment divided by second moment $`2/r_j`$, and each compound Poisson Lévy measure has that ratio $`3/r_j`$. Thus the total third Lévy moment is at most $`3V/r`$. Taylor's integral remainder for the compensated exponent, followed by interpolation between the two complex exponents, gives
```math
 |\psi(v/\sqrt V)-e^{-v^2/2}|
 \le \frac{|v|^3}{2B}e^{-v^2/4}\qquad(|v|\le B).
```
After weighting by $`v^2`$ and integrating over this band the error is at most $`64/B`$.

For $`|u|\ge r`$, one compound Poisson term alone gives $`|\psi(u)|\le e^{-\Lambda/30}`$. At $`r\le1`$ the root supplies exponent at least $`\lambda/(8r)`$. At $`r\ge1`$ use $`r\le d_j<2r`$, so $`r_j\le3r`$, $`d_j^2/r_j\ge r/3`$ and $`u^2/(r_j^2+u^2)\ge1/10`$. In addition, choose a central gamma with $`\max(8,r)\le d_j<2\max(8,r)`$. Its contribution is at most $`(1+(u/(17R))^2)^{-4}`$ with $`R=\max(1,r)`$. These independent factors multiply.

For $`\lambda\ge1`$ we have $`V R^2\le41\Lambda^3`$. In fact for $`r\le1`$, bound the root directly and use $`r_j\ge d_j/2`$ for $`j\ge1`$. Since $`\sum_{j\ge1}1/d_j=2`$, this gives $`V\le41\lambda/r^3`$. For $`r\ge1`$, split at $`d_j=r`$. Below the split, $`r_j\ge r`$, $`\sum d_j<2r`$ and $`\sum d_j^2<4r^2/3`$. Above it $`r_j\ge d_j`$ and $`\sum1/d_j\le2/r`$. Hence $`V\le11\lambda/r`$. Since $`\int_{\mathbb R}y^2(1+y^2)^{-4}dy<2`$, the contribution from the complementary band satisfies
```math
 \int_{|v|\ge B}v^2|\psi(v/\sqrt V)|\,dv
 \le 2(17R\sqrt V)^3e^{-\Lambda/30}
 <3\cdot10^6\Lambda^{9/2}e^{-\Lambda/30}.
```
For $`\lambda\ge4096`$ we have $`\Lambda\ge4096`$, $`B\ge32`$ and $`64/B\le2`$. The last upper bound is less than $`1/100`$ at 4096 and decreases thereafter by logarithmic differentiation. Meanwhile $`\int_{-B}^B v^2 e^{-v^2/2}dv>2.4`$, using $`\sqrt{2\pi}`$ for the full integral and $`2(4+1/4)e^{-8}`$ as an upper bound for the tails beyond 4. Therefore
```math
 \int_{\mathbb R}v^2\Re\psi(v/\sqrt V)\,dv>0.
```
By inversion the second derivative of the tilted density is negative at its mean. Its density there is positive by the binary unimodality and analyticity proved above, so its log curvature is negative too. Tilting preserves log curvature. As $`t`$ ranges from $`-\infty`$ to $`1/2`$, the mean runs strictly increasingly over the whole real line. Indeed its derivative is $`V`$, which has divergent integral at both ends by the lower bounds for $`r^2V`$.

For $`\lambda`$ in any compact subinterval of $`(0,\infty)`$, the preceding variance estimates give $`VR^2\le C\Lambda^3`$ when $`r\to0`$ or $`r\to\infty`$, with a constant depending only on the subinterval. In either direction $`\inf\Lambda\to\infty`$, hence the inversion inequality holds uniformly. The tilted means at fixed $`r`$ are continuous in $`\lambda`$ by the transform series. This gives common spatial tail cutoffs on each such parameter subinterval.

## Finiteness of the binary shape transitions

The set of $`\lambda\ge0`$ for which the binary limiting density fails log-concavity is a finite union of relatively open intervals. It contains $`[0,0.47]`$ and is disjoint from $`[4096,\infty)`$. Its last boundary lies strictly between $`0.47`$ and $`4096`$. The boundary density is globally log-concave and has a finite point where its log curvature and the spatial derivative of its log curvature both vanish.

To prove finiteness, normalize the variable to $`W_{2,\lambda}/(1+\lambda)`$. This positive scaling preserves the curvature sign. With $`s`$ the transform argument and $`h=s/[d_j(1+\lambda)]`$, the centered cumulant at level $`j`$ and its derivative at fixed $`s`$ are
```math
 K_j=-s-d_j\log(1-h)+\lambda d_j((1-h)^{-1}-1),\qquad
 \partial_\lambda K_j
 =-\frac{\lambda d_j}{1+\lambda}\frac{h^2}{(1-h)^2}.
```
For $`\lambda`$ in a small complex neighborhood of any compact positive real interval, $`1+\lambda`$ stays in a sector about the positive real axis with opening less than $`\pi/2`$. Along $`s=it`$ with $`t`$ real, this gives $`|1-h|\ge c(1+|h|)`$ and a consistent principal logarithm. The tail of the cumulant series on every bounded frequency band converges locally uniformly by its quadratic remainders of order $`O(|s|^2/d_j)`$. The derivative formula gives a bound on the whole frequency axis,
```math
 \left|\sum_j\partial_\lambda K_j\right|
 \le C\sum_j d_j\min\{1,t^2/d_j^2\}\le C'|t|.
```
The last estimate splits the dyadic sum at $`d_j=|t|`$. At real parameters the single-level Fourier estimate above gives a uniform bound $`C_0e^{-c_0|t|}`$ after normalization. Integrating the derivative estimate vertically in $`\lambda`$ and narrowing the complex neighborhood gives $`C_0e^{-c_0|t|/2}`$ there. Fourier inversion now extends the normalized density jointly holomorphically in $`\lambda`$ and in $`x`$ on a strip about the real $`x`$-axis. All fixed spatial derivatives have the same local analyticity.

Take a closed positive parameter interval containing $`[0.47,4096]`$ in its interior. The uniform tail theorem localizes every failure there to a common compact spatial interval, also in normalized coordinates. On this box the analytic function $`f f''-(f')^2`$ is a restricted analytic function. The projection of its strict positivity set onto the parameter line is definable in the real field with restricted analytic functions, hence is a finite union of points and intervals. This uses the analytic case of [Rolin, Speissegger and Wilkie, Theorem 1](https://doi.org/10.1090/S0894-0347-03-00427-2), applied with $`M_n=n!`$. The projection is relatively open by continuity. Below the box all parameters fail, and above it every parameter succeeds.

Failure is open at $`0.47`$ by the strict witness there. At 4096, strict curvature, common tail cutoffs and compactness give an open neighborhood of success. At the final boundary take a sequence of failures approaching from below. The positive-curvature witnesses lie in a common compact spatial interval, so some subsequence converges to a point with nonnegative log curvature at the boundary parameter. Openness excludes positive curvature there or anywhere else at that parameter. Therefore zero is a spatial maximum of the log curvature at this point and its first spatial derivative vanishes.

## Higher derivatives at every arity

For every $`m\ge2`$, the density of $`W_{m,\lambda}`$ is **bell-shaped if and only if $`\lambda=0`$**. Here bell shape means that its $`n`$th derivative changes sign exactly $`n`$ times for every $`n\ge1`$.

Put $`d_j=m^j/2`$, $`\nu=m-1`$. The positive-jump Lévy density is a sum of the gamma and compound Poisson contributions at each level,
```math
 \rho(x)=\sum_j\left(\nu d_j e^{-d_jx}/x+\lambda d_j^2e^{-d_jx}\right)
 =\int_{(0,\infty)} e^{-sx}\,\sigma(ds),\qquad x>0,
```
where
```math
 \sigma(ds)=\sum_j\left[\nu d_j\mathbf 1_{[d_j,\infty)}(s)\,ds
              +\lambda d_j^2\delta_{d_j}(ds)\right].
```
All terms here are nonnegative. The uniqueness of the Lévy measure fixes $`\rho`$, and uniqueness of Laplace transforms fixes $`\sigma`$.

For a bell-shaped probability density the Stieltjes representation of its log Fourier transform requires $`\sigma(ds)=\varphi(s)ds`$ on the positive axis, for a Borel function $`\varphi`$. Indeed, in that representation write $`(s+i\xi)^{-1}=\int_0^\infty e^{-sx-i\xi x}dx`$ for $`s>0`$. The constant and linear compensation terms affect only the normalization and drift. Equivalently one may subtract the value and first derivative at $`\xi=0`$ before using the identity, since our law has finite variance. The negative half-axis contributes only negative jumps. This is the necessity direction of [Kwaśnicki and Simon, Theorems 1.1 and 1.3](https://arxiv.org/pdf/1910.07752#page=2). Every $`\lambda>0`$ gives $`\sigma`$ an atom at $`1/2`$, so bell shape fails.

For $`\lambda=0`$ the spectral function $`\varphi(s)=\sum_j\nu d_j\mathbf 1_{[d_j,\infty)}(s)`$ is nondecreasing. It vanishes near zero and grows at most linearly, so the level-crossing and integrability conditions of the same theorem hold. The regularity condition at frequency zero follows from continuity of the characteristic function there. This proves weak bell shape, which is equivalent to bell shape for a smooth density. For $`\lambda>0`$ some derivative has more sign changes than its order, since each derivative vanishes at both infinities and successive applications of the mean value theorem give at least $`n`$ changes at order $`n`$. Any finite set of alternating signs witnessing this excess persists along a finite-parameter sequence converging to that concentration limit by the derivative convergence above.

## Remaining shape questions

* For finite symmetric binary beta splits the [largest globally log-concave parameter](critical-saddle.md) is known. Excluding an earlier loss and return, global unimodality at every parameter, and global log-concavity of the [zero-parameter endpoint law](beta-zero-window.md) are distinct questions. The concentration theorems here control a second limit as the parameters increase.
* For finite asymmetric binary beta splits the [known boundary arcs and exact identities](asymmetric-beta.md) leave the global phase diagram and general peak count open. In particular, the [line with one beta parameter fixed at one](beta-one-line.md) still has no classification for every positive value of the other parameter.
* In the binary concentration family the complete peak count is one. The number of log-concavity transitions is finite. Their exact number and locations, including whether the transition is unique, remain open. For higher arities every near-balanced concentration limit in the regime specified at the outset has strictly negative log curvature everywhere. The transfer to finite Dirichlet parameters is on fixed spatial intervals.
* For arbitrary split laws, [smooth binary examples](split-shape.md#as-many-modes-as-desired-with-two-binary-split-shapes) already preclude a universal bound on peak count. Allowing unary splits gives a [fixed two-shape model](geometric-peaks.md) with infinitely many peaks for some parameters and one for others. There the periodic criterion is exact, while a single transition in its parameter has yet to be established.
