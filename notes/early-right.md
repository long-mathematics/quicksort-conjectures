# Right saddle continuation down to tilt 235

Throughout the critical bracket $`|a-12.0094953987258|\le10^{-13}`$, the density of $`Y=\mu_aX_a`$ has strictly negative logarithmic curvature at $`K'(t)`$ for every $`t\ge235`$. This includes every spatial point $`48Y\ge 2.1\cdot10^6`$ in the plotting scale. The conclusion holds also at $`K'(t)+st`$ after Gaussian smoothing of variance $`s\ge0`$ in entropy units.

The proof fills the compact tilt interval $`[235,308]`$ below the [previous far-right inversion](right-inversion.md). It uses the [sharp bound for the right tilted mean](right-mean.md) and the [horizontal contour identity](beta-right-cutoff.md#centered-fourier-estimates). The [scalar verifier](../scripts/check_early_right.py) evaluates the bounds below with Arb balls.

## Shift estimates and smaller-child moments

Write $`n=\lambda(t)=P e^{dt}/t`$, $`d=\mu_a/a`$, $`c=\psi_0(a+1)`$ with $`\psi_0`$ the digamma function, and $`F(t)=t^{a-1+t}\mathbb E e^{tY}`$, $`w=\log F`$. Here $`18.18<P<18.19`$ and $`.056<d<.05602`$. The mean bound is
```math
 n-\log n+c-.001\le w'(t)\le n-\log n+c+1.66\qquad(t\ge70).
```
In particular the centered tilted variable $`A=(Y-K'(t))/\sqrt n`$ has absolute even moment of order $`j`$ bounded, for $`t-k/\sqrt n\ge70`$, by
```math
 D_j(t,k)=\frac{j!}{k^j}\left[\exp(.0285 e^{.057k/\sqrt n} k^2)
                  \frac{1+e^{1.661k/\sqrt n}}2-1\right].
```
This follows by integrating the mean bound in each direction and using the cosh series. Each bound decreases with $`n`$.

We use the smaller-child bounds $`11/n<m=\mathbb E_t v<13/n`$, $`\mathbb E_t v^2<165/n^2`$ and $`\mathbb E_t e^{kv}\le1+13k/n`$ through rate $`k=8`$ on $`185\le t\le309`$. Here $`n>3000`$. We give the substitutions needed to lower the endpoint of the [original estimates](beta-right-cutoff.md#constants-and-real-tilts). For $`v\le12`$, put $`x=nv`$. The ratio of the law of $`x`$ to the unit-rate Gamma$`(a)`$ density is at most
```math
 \exp\!\left(\{x(\log x-c+.021)+.0285 x^2\}/n\right).
```
Indeed $`K(v)\le.02v`$ by the real grid, and the derivative of the baseline $`\lambda-\log\lambda+c`$ is at most $`.057n`$ on $`[t-12,t]`$. The support ends at $`t/2`$. For $`x\le100`$ the upper bound after inclusion of $`e^{8v}`$ is dominated by the same gamma integrand with exponential factor $`e^{-.9956x}`$ in place of $`e^{-x}`$. Without $`e^{8v}`$ the rate is at least $`.998`$. For $`100\le x\le200\log n`$ the weighted rate is at least $`.979`$. All losses in these comparisons are bounded at $`n=3000`$, since $`\log(200\log n)/n`$ and $`\log n/n`$ decrease. Above 100 the integral at rate $`.979`$ with power $`a+j-1`$ is at most its full integral multiplied by $`2^{a+j}e^{-.979\cdot50}`$.

For $`h=200\log n/n`$ and $`j=0,1,2`$ the integral of $`v^je^{8v}`$ over $`v>h`$ is below $`n^{-30}`$. On $`v\le12`$ the previous lower mean bound gives $`w'(t-v)\ge e^{-.057\cdot12}n-\log n+c-.001`$ and $`K(v)+v\log v\le(.02+\log12)v`$. This yields a weighted gamma majorant of rate $`.48n`$. Above $`x=200\log n`$ extract the factor $`n^{-46}`$, then integrate at rate $`.24n`$. On $`12\le v\le t/2`$ convexity of $`w`$ from 12 onward makes $`w(v)+w(t-v)`$ nonincreasing. The bound at 12 thus applies to the unweighted density there. Bounding the remaining factors costs at most $`t^3 e^{4t}n^a12^{a-1}e^{-5.76n}`$, which is below $`e^{-200}n^{-40}`$ in this compact range. The gamma upper bounds now yield the claimed second moment and $`\mathbb E_t[v e^{8v}]<13/n`$. For the lower bound on $`m`$ use $`w(t-v)-w(t)\ge-w'(t)v`$, $`K(v)\ge0`$ and $`v\log(nv)\ge-1/(en)`$. This compares with a lower gamma integrand of rate $`1.003n`$, omitting only its tail beyond $`t/2`$.

For $`160\le t\le309`$ the vertical contour obeys $`|\mathcal V(t,y)|\le2\cdot10^7e^{-.5n}\sup_{y/2\le r\le y}|C(t/2,r)|`$. In the cited contour bound, integrate the difference $`K'(s)-K'(s-t/2)`$ on $`[t-1,t]`$ and use $`K'(t-1)-K'(t/2)>.5n`$. The sharp mean estimate gives this last inequality by subtracting the baseline
```math
 B_0(t)=n-dt-\log P+c-1-(a-1)/t
```
at the two arguments, since $`B_0-.001\le K'\le B_0+1.66`$. Here $`\lambda(t-1)\ge e^{-.057}n`$ and $`\lambda(t/2)=2e^{-dt/2}n`$. For all these tilts $`|R_z(v)|\le1`$, $`|R_z(v)-1|\le3yv/t`$ as in the same contour proof.

## Starting and propagating the frequency envelope

Put $`g_t(q)=e^{-iyK'(t)}C(t,y)`$ and $`q=\sqrt n\,y`$. The uniform strip estimate $`q^4|g_t(q)|<e^{192}`$ holds for $`80\le t\le310`$. Use the established untilted bound $`2e^{-.0001|y|}`$ and the three-lines estimate on the strip $`[0,311]`$. The real boundary has $`K(311)\le311K'(311)<8\cdot10^8`$. Up to physical frequency $`10^{16}`$ use modulus at most one, then use $`\exp(8\cdot10^8+311^2+1-y/(311\cdot10^4))`$. These bounds give uniform decay on every compact tilt interval used below.

We claim
```math
 q^4|g_t(q)|<L(t)=8000+e^{38-.8(t-185)}
 \qquad(160\le t\le309).
```
For $`160\le t\le185`$, multiplying the horizontal contour bound by $`y^4`$ gives at most $`t^4`$, by $`|\rho|=(1+y^2/t^2)^{-a/2}`$. The vertical bound multiplied by $`y^4`$ contributes at most $`2\cdot10^7\,16e^{192-.5n}`$ since $`\lambda(t/2)>1`$. This bound is below $`e^{-200}`$ throughout. Now $`n^2(t^4+e^{-200})<e^{38}\le L(t)`$.

At a first contact above 185 with $`q>1.45t`$, restrict the horizontal contour first to $`v\le12`$. Every required previous tilt lies above 160. The preceding envelopes, $`L(t-v)/L(t)\le e^{.8v}`$ and $`n/\lambda(t-v)\le e^{.057v}`$ bound its contribution to $`q^4|g_t|/L(t)`$ by
```math
 \frac{1+13(.914)/n}{1+6(1.45)^2/n}<1-.5/n .
```
The strict inequality uses $`n>3000`$. For $`v>12`$ the crude strip estimate gives a contribution at most $`e^{192+.057\cdot309}\mathbb P_t(v>12)/L(t)`$, with the probability at most $`e^{-200}n^{-40}`$. The vertical contribution costs at most $`2\cdot10^7\,16\exp(192+.057\cdot309-.5n)/L(t)`$. Together these errors cost less than $`.5/n`$. For $`q\le1.45t`$ and $`t\le202`$, the trivial bound $`(1.45\cdot202)^4<L(202)`$ rules out contact.

The remaining argument uses the centered equation $`g'=\mathcal A g+E`$ from the [preceding inversion](right-inversion.md). At fixed $`q`$, its coefficients satisfy
```math
 \mathcal A=\frac{i(1-\rho^{-1})}{m\sqrt n},\qquad
 |E|\le\frac{1}{m\sqrt n}\left[\frac{\mathbb E_t v^2}{2}
     \sup_{t-h\le T\le t}|\partial_T^2C(T,y)|
     +\frac{3ym}{t}\sup_{t-h\le T\le t}|C(T,y)|\right]+n^{-19}.
```
Indeed the part above $`h`$ is bounded before division by the integral of $`4+v\sqrt{nD_2(200,2)}`$, using the preceding tail. The vertical term has $`|\rho^{-1}|<2`$ for $`q\le1.45t`$ and $`t\ge202`$. Put $`V=D_2(200,2)<.075`$, $`M=D_8(200,10)<.008`$ with $`n`$ in the formula bounded below by $`18.18e^{.056t}/t`$. We have $`|\partial_T^2 C|\le2n V`$ and $`|E|\le E_0/\sqrt n`$ where $`E_0=15V+3y_{\max}/t+.001`$, $`y_{\max}=1.45t/\sqrt n`$.

Up to $`q=27`$ the phase bound gives $`\Re\mathcal A\le-.04q`$, since $`y\le27/\sqrt{\lambda(202)}<.32`$. Consequently $`|g|\le e^{-.02q^2}+E_0 H(q)/\sqrt n`$, where $`H(q)=\int_0^q e^{-.02(q^2-r^2)}dr\le50/q`$. For $`q\ge20`$ split at $`q/2`$ to obtain $`H(q)\le (q/2)e^{-.015q^2}+1/(.03q)<35/q`$. For the smaller frequencies use $`50\cdot20^3<35\cdot27^3`$ in the same maximum estimate. The verifier checks the resulting upper bound on $`q^4|g|`$ against $`L`$ on every unit interval of tilts.

At a possible contact with $`27\le q\le1.45t`$, for $`T\in[t-h,t]`$ and $`|r-\sqrt{\lambda(T)}y|\le6`$ the envelope furnishes $`|g_T(r)|\le\delta=\min(1,3.7L(t)/q^4)`$. This includes $`T=t`$ by first-contact continuity. Apply the symmetric seven-point difference from the preceding inversion with step $`2\delta^{1/8}`$. Since its absolute weight sum is below 6.045 and eighth-order remainder coefficient is below .0056,
```math
 |g_T''|\le(6.045/4+.0056\cdot64M)\delta^{3/4}.
```
Using $`|\partial_T^2C|\le n(|g_T''|+V|g_T|)`$ in the contour equation now bounds $`q^3|E|/L`$ by $`33/(\sqrt n\,L^{1/4})+13/(nt)`$. The slack in 33 absorbs the $`n^{-19}`$ term. At an interior maximum of $`q^4|g|`$ one has $`(|g|)'=-4|g|/q`$. But $`-\Re\mathcal A/q`$ is at least $`(.67-a/t)\operatorname{sinc}(.68y_{\max})/13`$, because $`\mu y-a\arctan(y/t)\ge(\mu-a/t)y`$. The verifier bounds this strictly above $`4/27^2+q^3|E|/L`$ on the unit tilt intervals. This contradicts the required derivative and completes the envelope.

## Four successive inversion estimates

For $`232\le t\le309`$, $`L(t)<8010`$. Use $`V=D_2(232,2)`$, $`M_4=D_4(232,7)`$ and $`M_8=D_8(232,10)`$ throughout, and replace $`n`$ in upper bounds by $`b=18.18e^{.056\cdot232}/232`$. For $`q\le240`$ the phase estimates give $`\Re\mathcal A\le-.041q`$ and
```math
 |\mathcal A+\beta q|\le\frac{.28q^2}{11\sqrt b},
 \qquad \beta=\frac{\mu-a/t}{mn}<.062 .
```
The second derivative of $`e^{-i\mu y}(1+iy/t)^a`$ has modulus below $`.56`$ for $`y\le240/\sqrt b`$. Also $`\beta>.041`$ by taking the zero-frequency limit of the damping inequality.

Start from the decreasing envelope $`G_0(q)=\min(1,8010/q^4)`$. Each pass tightens the envelope on a uniform mesh of width $`s=1/32`$. For a cell $`[x,z]`$, $`z=x+s`$, the previous envelope bounds the stencil centered at $`\sqrt{\lambda(T)}y`$ because $`\sqrt{\lambda(T)/n}>.998`$ and $`h<.07`$. Let $`G`$ be the previous monotone cell envelope and read every argument at its left cell edge, clamping negative arguments to zero. Write $`g_*=G(.998x)`$. For each integer $`2\le k\le9`$ both
```math
 \frac{6.045G(.998x-k)}{(k/3)^2}+.0056M_8(k/3)^6,\qquad
 \frac{4G(.998x-k)}{k^2}+M_4k^2/12
```
bound $`|g_T''|`$, by the seven-point stencil and the three-point difference respectively. Let $`D`$ be the minimum of $`2V`$ and $`Vg_*`$ plus the least of these bounds. The contour forcing on the cell is at most
```math
 e=7.5D/\sqrt b+3z g_* /(232b)+10^{-55}.
```
In the four successive passes restrict the upper frequencies to 230, 220, 210 and 200, respectively. This leaves room for every previous stencil. Increase the lower admissible tilt by $`.07`$ at each step so all earlier $`T`$ needed are covered.

Given an upper bound $`U`$ on $`|g(x)|`$, variation of constants gives a cell supremum $`U+se`$ and right endpoint bound $`e^{-.041xs}U+se`$. Start at $`U=1`$, take the minimum with the original envelope on the cell whenever it is smaller, and then take the decreasing majorant of the cell suprema from the right. In the last pass bound also $`|g-e^{-\beta q^2/2}|`$ by the identical recurrence starting at zero with forcing increased by $`.28 z^2e^{-.041x^2/2}/(11\sqrt b)`$. This comparison keeps the complex coefficient $`\mathcal A`$ acting on the difference.

Summing the last cell bounds against $`q^2`$ costs less than 28.345 on $`[0,200]`$. The envelope bounds the exterior absolute cost by $`8010/200=40.05`$. These total less than 80, whereas $`\int_0^{20}q^2e^{-.031q^2}dq>80`$. For frequencies up to 8 the real part of $`g`$ is positive by direct comparison on every cell. From 8 to 20 the running lower sum for the integral stays positive even after the potential loss on the next cell. This proves $`\Re\int_0^u q^2g_t(q)dq>0`$ for each $`u>0`$, whenever $`235\le t\le308`$. The [far-right inversion](right-inversion.md) supplies subsequent tilts. Integration by parts against a Gaussian smoothing multiplier preserves positivity. Fourier inversion and undoing the tilt prove the strict logarithmic curvature conclusions. Finally $`48K'(235)<48(\lambda(235)+3)<2.1\cdot10^6`$ by the sharp mean estimate and $`K'`$ is strictly increasing to infinity.
