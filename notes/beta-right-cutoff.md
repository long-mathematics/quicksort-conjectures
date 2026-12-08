# An explicit right cutoff near the beta threshold

**Research note · 8 December 2026.** Proposed proof awaiting independent review. In the notation of the [right-tail argument](beta-right-curvature.md) take $`12\le a\le12.01`$ and $`Y=\mu X_a`$. We obtain a finite upper endpoint for the search for a hidden failure on the right. The size of the endpoint leaves a large gap.

**Theorem.** In the scale $`Z=48Y`$ of the [certified window](beta-window.md), the logarithmic curvature of the density is strictly negative everywhere on $`[10^{12},\infty)`$. This applies at the [critical parameter](beta-transition.md). Thus any point of strictly positive log curvature on the right of the [extended window](critical-window.md) at the critical parameter must belong to $`(84,10^{12})`$.

We prove strict negativity in entropy units at $`K'(t)`$ for all $`t\ge470`$, where $`\psi(z)=\mathbb E e^{zY}`$ and $`K(t)=\log\psi(t)`$. The proof makes the contour method quantitative. In particular a second estimate for a centered characteristic function uses the first one to bound the forcing term of its differential equation.

## Constants and real tilts

Put $`U\sim\operatorname{Beta}(a,a)`$, $`H=-U\log U-(1-U)\log(1-U)`$, $`\mu=\mathbb EH`$, $`d=\mu/a`$, $`c_a=1/\mathrm B(a,a)`$ and
```math
 \lambda=\lambda(t)=\left(\frac{\Gamma(2a+1)}{\Gamma(a+1)}\right)^{1/a}
                 \frac{e^{dt}}t,\qquad
 F(t)=t^{a-1+t}\psi(t),\qquad w=\log F .
```
We use the elementary bounds
```math
 .67<\mu<.68,\quad .055<d<.057,\quad
 c_a<2\cdot10^7,\qquad 15e^{.055t}/t<\lambda(t)<20e^{.057t}/t .
```
Indeed $`\mu`$ increases since its derivative is $`\operatorname{Cov}(H,\log(U(1-U)))>0`$ by symmetry and monotonicity on the folded split interval. At 12 it is $`\sum_{j=13}^{24}1/j`$ and its derivative is bounded above by twice the trigamma at 25, less than $`1/12`$ by the series. For the gamma ratios use monotonicity and $`\Gamma(n+\delta)\le\Gamma(n)n^\delta`$ by log-convexity for $`0\le\delta\le1`$.

First $`K(v)\le v^2`$ for $`0\le v\le12`$. By the centered [split recursion](beta-right-curvature.md) and iteration from zero, followed by Fatou's lemma, it suffices to check
```math
 \mathbb E e^J\le1,\qquad J=v(\mu-H)-2v^2 U(1-U).
```
Here $`\mathbb EJ<-.47v^2`$ for $`v>0`$, and $`\operatorname{Var}(H)\le .68\cdot .024`$ by the bounded range about the mean. Thus $`\mathbb EJ^2\le .033v^2+.5v^4`$. For $`v\le .6`$ use $`e^J\le1+J+e^{.408}J^2/2`$. For $`.6\le v\le2`$ the exponent is at most $`.16v-.34v^2`$ on $`[.22,.78]`$. The exceptional probability is at most
```math
 4\cdot10^7\frac{.172^{11}}{11\cdot3.25}<.0044
```
using the tangent line to $`\log(u(1-u))`$ at $`.22`$ on the smaller half. Hence the expectation is at most $`e^{.16\cdot .6-.34\cdot .6^2}+.0044e^{1.36}<1`$. For $`2\le v\le12`$ use $`[.12,.88]`$ instead. The exponent there is at most $`.32v-.21v^2`$ and the exceptional probability is at most $`4\cdot10^7(.12)^{12}/12<.00003`$. Then $`e^{.64-.84}+.00003 e^{8.16}<1`$.

Write $`\mathbb E_t`$ for the exponential tilt by $`e^{tY}`$, and $`v=t\min(U,1-U)`$ for the smaller child argument. The [real split identity](beta-right-curvature.md#the-real-tilt-and-the-smaller-child) gives its probability density
```math
 p_t(v)=\lambda^a F(v)e^{w(t-v)-w(t)}/\Gamma(a),\qquad 0<v<t/2 .
```
We will use, for $`t\ge300`$,
```math
 \begin{aligned}
 |K'(t)-\lambda|&\le D=12\log\lambda+16,\\
 11/\lambda\le m=\mathbb E_t v&\le13/\lambda,\qquad
 \mathbb E_t v^2\le165/\lambda^2,\qquad
 \mathbb E_t e^{kv}\le1+13k/\lambda\quad(0\le k\le8).
 \end{aligned}
 \tag{1}
```

Here are explicit estimates for (1). We have $`\lambda>7\cdot10^5`$ and $`t<\sqrt\lambda`$ for $`t\ge300`$. First, even for $`t\ge250`$,
```math
 q=w'(t)\ge\lambda-\log\lambda-1 .
```
Indeed $`w''(z)=K''(z)+1/z-(a-1)/z^2>0`$ for real $`z\ge12`$. In the integral of $`p_t`$ use $`w(t-v)-w(t)\ge-qv`$, $`K(v)\ge0`$ and $`v\log v\ge-v\log\lambda-1/(e\lambda)`$. This gives
```math
 1\ \ge\ e^{-1/(e\lambda)}
 \left(\frac{\lambda}{q+\log\lambda}\right)^a
 (1-2^a e^{-(q+\log\lambda)t/4}).
```
The missing gamma tail uses its exponential moment at half the rate. Since $`q\ge1+\log t`$ and $`\lambda>10^4`$, the subtracted quantity is below $`\lambda^{-2}`$, proving the bound.

For $`t\ge300`$ set $`h=200\log\lambda/\lambda<.004`$. On $`0<v\le12`$, integrating the lower bound on $`w'`$ gives $`w(t-v)-w(t)\le-.49\lambda v`$ since $`\lambda(t-r)\ge e^{-.057r}\lambda`$ there. Also $`F(v)\le v^{a-1}e^{15v}`$. Thus
```math
 p_t(v)\le\lambda^a v^{a-1}e^{-.48\lambda v}/\Gamma(a)
 \quad(0<v\le12).
```
For $`12\le v\le t/2`$, $`w(v)+w(t-v)`$ is nonincreasing, so the bound at 12 applies throughout. In particular for $`j=0,1,2`$,
```math
 \int_h^{t/2} v^j e^{8v}p_t(v)\,dv <\lambda^{-30}.
```
For the first part use $`e^{-.23\lambda h}=\lambda^{-46}`$ and integrate a gamma kernel of rate $`.24\lambda`$ with factor $`\Gamma(a+j)/(\Gamma(a)\lambda^j\cdot .24^{a+j})<10^{12}`$. For the remaining part use $`t^3 e^{4t}\lambda^a12^{a-1}e^{-5.76\lambda}<\lambda^{-40}`$.

Apply the density identity at $`T=t+h`$, retaining $`0<v\le h`$. Its missing probability is at most $`\lambda^{-30}`$ since $`200\log\lambda(T)/\lambda(T)\le h`$. Convexity gives $`w(T-v)-w(T)\le-qv`$ there. Thus
```math
 1-\lambda^{-30}\le(\lambda(T)/(q-15))^a,\qquad
 q\le\lambda+12\log\lambda+16 ,
```
using $`\lambda(T)\le\lambda e^{.057h}`$. Since $`q-K'(t)=1+\log t+(a-1)/t`$, the two bounds on $`q`$ give the first line of (1).

On $`0<v\le h`$ the lower bound on $`w'`$ gives
```math
 e^{8v}p_t(v)\le \lambda^a v^{a-1} e^{-.999\lambda v}/\Gamma(a).
```
Indeed the losses in the rate are at most $` .057\lambda h+\log\lambda+1+15+8 < .001\lambda`$. Integrating this estimate and using the preceding tail bound yields $`\mathbb E_t[v e^{8v}]\le13/\lambda`$ and the second moment bound. Use $`e^{kv}\le1+kv e^{8v}`$ for the last bound in (1). The lower bound on $`m`$ follows by integrating $`v p_t(v)`$ with the earlier gamma lower bound of rate $`q+\log\lambda\le1.001\lambda`$. The omitted gamma tail of shape $`a+1`$ is again below $`\lambda^{-2}`$.

A consequence for the centered tilted variable $`A=(Y-K'(t))/\sqrt\lambda`$ is
```math
 \mathbb E_t A^2\le .15,\qquad \mathbb E_t A^4\le .12
 \qquad (t\ge390).
 \tag{2}
```
In fact $`D/\sqrt\lambda<.027`$ there. Integrating the first estimate in (1) over increments $`|u|\le4/\sqrt\lambda`$ gives
```math
 K(t+u)-K(t)-u K'(t)
 \le .029\lambda u^2 + 2.1D|u| .
```
Here $`|\lambda'(t+r)|\le .058\lambda(t)`$ on the short interval and $`D(t+r)\le1.1D(t)`$. Thus $`\mathbb E_t\cosh(4A)\le e^{.029\cdot16+2.1\cdot .027\cdot4}<2.01`$. The nonnegative even terms give (2).

## Centered Fourier estimates

Use the [contour identity](beta-right-curvature.md#a-contour-identity-with-two-frequency-ranges), with $`z=t+iy`$, $`y\ge0`$,
```math
 C(t,y)=\psi(t+iy)/\psi(t)
       =\rho\,\mathbb E_t[R_z(v)C(t-v,y)]+\mathcal V(t,y),
 \quad \rho=e^{i\mu y}(t/z)^a .
```
For $`t\ge398`$ the two multipliers obey
```math
 |R_z(v)|\le1,\qquad |R_z(v)-1|\le3yv/t .
```
Indeed for $`P(z)=z^{a-1+z}`$ the real part of $`(\log P)'(s+iy)-(\log P)'(s)`$ is
```math
 \tfrac12\log(1+(y/s)^2)-\frac{a-1}{s}\frac{(y/s)^2}{1+(y/s)^2}\ge0
```
for $`s\ge t/2`$. Integrate in $`s`$ from $`t-v`$ to $`t`$ with a minus sign to bound the modulus of $`R_z`$. The second bound follows by integrating in $`y`$ using $`|(\log P)''(s+iy)|\le3/t`$.

For $`b=y/t`$ the vertical integral satisfies
```math
 |\mathcal V(t,y)|\le 2\cdot10^7 e^{-.6\lambda}
   \sup_{y/2\le r\le y}|C(t/2,r)| .
 \tag{3}
```
In fact $`K(t)-2K(t/2)\ge K'(t-1)-K'(t/2)\ge .6\lambda`$ by integrating the difference of the derivatives on the last unit interval, using (1) and $`K'(t/2)\le K'(t-30)`$. The exponential powers of $`P`$ contribute at most $`2^{-t}`$ by concavity as in the contour proof, absorbing $`e^{\mu t}`$. The algebraic powers after scaling the integration variable by $`t`$ contribute at most
```math
 (1+b^2)^{(1-2a)/2}\int_0^b
    [(1/4+r^2)(1/4+(b-r)^2)]^{(a-1)/2}\,dr
 \le b/\sqrt{1+b^2}\le1 .
```
Keep the larger-frequency characteristic function and bound the other by one.

In what follows $`q=\sqrt\lambda\,y`$ denotes a frequency, and $`g_t(q)=e^{-iyK'(t)}C(t,y)=\mathbb E_t e^{iqA}`$. First take $`t\ge398`$, $`0\le y\le1`$. Taylor expansion in $`t`$ of $`C(t-v,y)`$ at $`t`$ gives
```math
 \partial_q g_t=\mathcal A g_t + E,\qquad
 \mathcal A=\frac{i(1-\rho^{-1})}{m\sqrt\lambda},
 \qquad |E|\le 2.4/\sqrt\lambda .
 \tag{4}
```
Indeed $`\partial_q g_t=i e^{-iyK'(t)}\partial_t C(t,y)/\sqrt\lambda`$ with $`y`$ fixed in the last derivative. In the contour identity divided by $`\rho`$ the error from replacing $`R_z`$ by one is at most $`3ym/t`$. For $`v\le h`$ the Taylor remainder is bounded by $`.15\lambda v^2`$, using $`|\partial_t^2 C|\le2K''`$ and (2) on the short interval. For $`v>h`$ bound it by $`2+v\sqrt{.15\lambda}`$ using Cauchy–Schwarz. This last integrated error and $`|\mathcal V/\rho|`$ together are below $`\lambda^{-20}`$. Divide the sum by $`m\sqrt\lambda`$ and use (1) to obtain (4).

Writing $`\beta=(\mu-a/t)/(m\lambda)`$, we have
```math
 .04<\beta<.062,\quad \Re\mathcal A\le-.04q,\qquad
 |\mathcal A+\beta q|\le q^2/(11\sqrt\lambda).
```
The damping follows from $`\sin(\mu y-a\arctan(y/t))\ge .57y`$. For the last estimate expand $`\rho^{-1}=e^{-i\mu y}(1+iy/t)^a`$ through degree one, bounding the modulus of its second derivative by 2 on $`[0,1]`$ from the product formula. Variation of constants in (4) gives
```math
 \begin{aligned}
 |g_t(q)|&\le e^{-.02q^2}+\frac{120}{q\sqrt\lambda}\quad(q>0),\\
 |g_t(q)-e^{-\beta q^2/2}|&\le (2.4q+q^3/33)/\sqrt\lambda .
 \end{aligned}
 \tag{5}
```
For the first bound use $`\int_0^q e^{-.02(q^2-r^2)}\,dr\le50/q`$. For the second compare with the Gaussian equation and use $`|g_t|\le1`$.

**A second pass.** Now let $`t\ge400`$ and $`40\le q\le4t`$. The forcing in (4) admits the better bound
```math
 |E|\le 5e^{-.009q^2}/\sqrt\lambda+60\lambda^{-3/4}q^{-1/2}+13/\lambda .
 \tag{6}
```
To check this, for $`t-h\le T\le t`$ put $`q'=\sqrt{\lambda(T)}y`$. For $`|r-q'|\le1`$, (5) applies at $`T`$ and gives
```math
 |g_T(r)|\le \delta=e^{-.018q^2}+130/(q\sqrt\lambda)<.001 .
```
Here $`q'\ge .999q`$, $`r\ge .97q`$, and $`r/\sqrt{\lambda(T)}<1`$. A centered second difference with step $`j=3\delta^{1/4}<1`$ and fourth derivative bounded by .12 from (2) yields
```math
 |g_T''(q')|\le 4\delta/j^2+.12 j^2/12 \le .535\sqrt\delta .
```
Twice differentiating the tilt at fixed frequency now gives
```math
 |\partial_T^2 C(T,y)|\le
   \lambda(T)|g_T''(q')|+K''(T)|g_T(q')|
 \le .56\lambda\sqrt\delta .
```
Thus the small-$`v`$ Taylor contribution to $`|E|`$ in (4) is at most $`.28\cdot165\sqrt\delta/(11\sqrt\lambda)`$. The $`R_z`$ error contributes at most $`3q/(\lambda t)\le12/\lambda`$ and the other errors are below $`1/\lambda`$. This proves (6).

Integrate (4) from $`q/2`$ to $`q`$ for $`80\le q\le4t`$, with initial modulus at most one. By (6),
```math
 |g_t(q)|\le e^{-.015q^2}
   +\frac{250e^{-.00225q^2}}{q\sqrt\lambda}
   +\frac{4300}{q^{3/2}\lambda^{3/4}}
   +\frac{700}{q\lambda} .
 \tag{7}
```

## All higher frequencies

For $`t\ge200`$ put
```math
 B(t)=10^4+\frac{4300(4t)^{5/2}}{\lambda^{3/4}}
              +\frac{700(4t)^3}{\lambda}
              +e^{300-6(t-400)} .
```
We claim
```math
 q^4|g_t(q)|<B(t)\quad(t\ge200,\ q\ge0).
 \tag{8}
```
For $`t\ge400`$ and $`q\le4t`$ use (5) up to 80 and (7) thereafter. Indeed $`\sup q^4e^{-.02q^2}<1400`$, $`120\cdot80^3/\sqrt{\lambda(400)}<5400`$, and the first two terms of (7) multiplied by $`q^4`$ have sum less than one for $`q\ge80`$.

**Starting the induction.** From the [certified Fourier bound](beta-transition.md#4-uniform-tail-and-parameter-differences) in the $`48Y`$ scaling we have $`|\psi(iy)|\le .015`$ for $`y\ge210`$. In fact
```math
 |\psi(iy)|\le 2e^{-.0001 |y|}\qquad(y\in\mathbb R).
```
To see this, $`e^{.0001y}|\psi(iy)|<.05`$ on $`[210,2100]`$. At a first contact with .05 above 2100, the two child frequencies give a product bounded by $`.05^2`$ unless the smaller fraction is below .1. On this exception the product is at most $`.05e^{.021}`$ and its probability is below .00003 as in the real tilt bounds. This contradicts contact. On $`[0,210]`$ use modulus at most one.

Apply the three-lines inequality on $`0\le\Re z\le800`$ to $`\psi(z)e^{(z-iy)^2}`$ with $`y\ge0`$. On the first boundary the log modulus is at most $`\log 2-.0001y+10^{-8}/4`$ by completing the square. On the second it is at most $`800^2+K(800)`$, with $`K(800)\le800K'(800)<1.7\cdot10^{21}`$ by (1). The function is bounded throughout the strip by the moment bound at the right boundary and convexity. Evaluating at $`z=t+iy`$ and using $`\psi(t)\ge1`$ gives
```math
 |C(t,y)|\le\min(1,\exp(2\cdot10^{21}-y/20000))\qquad(200\le t\le400).
```
Here $`\lambda(t)<4\cdot10^8`$. Split at $`y=10^{26}`$, using $`e^{-y/40000}`$ thereafter, to obtain $`q^4|g_t(q)|<e^{300}\le B(t)`$. The same three-lines argument with an arbitrarily large finite right boundary shows uniform decay faster than any power on each compact tilt interval.

**First contact.** Thus if (8) fails a first contact must occur at $`t>400`$, $`q>4t`$. Use the contour identity. For $`0<v\le t/2`$,
```math
 B(t-v)/B(t)\le e^{6v},\qquad \lambda(t)/\lambda(t-v)\le e^{.057v}.
```
The bounds follow term by term in $`B`$. Multiplying the horizontal contribution by $`q^4/B(t)`$ and using the previous tilts gives an upper bound
```math
 (1+y^2/t^2)^{-a/2}\mathbb E_t e^{6.2v}
 \le\frac{1+81/\lambda}{1+96/\lambda}
 <1-\frac{10}{\lambda}
```
by (1), $`a/2\ge6`$ and $`y/t>4/\sqrt\lambda`$. The vertical contribution in (3), with the same multiplier, is bounded above by
```math
 2\cdot10^7 e^{-.6\lambda}\,16e^{3t+.057 t}<1/\lambda .
```
Use (8) at $`t/2`$ and frequency at least $`y/2`$, and the same bounds on $`B`$ and $`\lambda`$. The strict saving contradicts contact and proves (8).

## Inversion at the tilted mean

For $`t\ge470`$ write $`Q=4t`$. We show
```math
 \Re\int_0^\infty q^2 g_t(q)\,dq>0 .
```
The integral on $`[0,20]`$ is at least
```math
 \int_0^{20} q^2 e^{-.031q^2}\,dq-420000/\sqrt\lambda
 > 80-420000/\sqrt\lambda
```
by (5). The Gaussian bound follows by integrating over the positive half-line and subtracting the tail by integration by parts. The cost in absolute value of $`[20,80]`$ is at most $`.2+384000/\sqrt\lambda`$ by the first line of (5). In fact $`\int_{20}^\infty q^2 e^{-.02q^2}dq<.2`$ by the same tail estimate. On $`[80,Q]`$ the first two terms of (7) give a cost below .01. The remaining terms there contribute at most $`4300\cdot(2/3) Q^{3/2}/\lambda^{3/4}+350Q^2/\lambda`$. Finally (8) bounds the integral beyond $`Q`$ by $`B(t)/Q`$. In total all losses are below
```math
 1+\frac{805000}{\sqrt\lambda}
   +\frac{7300 Q^{3/2}}{\lambda^{3/4}}
   +\frac{1100 Q^2}{\lambda}+\frac{10001}{Q}<50 .
```
For the last estimate each term is decreasing, and $`\lambda(470)>5.37\cdot10^9`$. Thus the second derivative of the centered tilted density at zero is strictly negative by Fourier inversion. Its log curvature is therefore strictly negative. Undoing the tilt and positive rescaling gives the same sign for the density of $`Y`$ at $`K'(t)`$.

The map $`K'`$ increases strictly and is unbounded by (1). Moreover $`48K'(470)\le48(\lambda(470)+D(470))<10^{12}`$ by the elementary upper bound on $`\lambda`$. This completes the proof.

## Consequences under Gaussian smoothing

The same estimates constrain **every** possible [Gaussian contact](gaussian-criterion.md) on the right, without an assumption of global log-concavity. In entropy units let $`s\ge0`$ denote the added Gaussian variance. At $`y=K'(t)+st`$ for $`t\ge470`$, the smoothed density has strictly negative log curvature. In particular, in the scale $`Z=48Y`$, any right-hand zero of the log curvature at **any** positive smoothing variance has position less than $`7\cdot10^{13}`$.

For the first assertion write $`J(u)=\Re\int_0^u q^2 g_t(q)\,dq`$. The preceding calculation actually gives $`J(u)>0`$ for every $`u>0`$. For $`u\ge20`$ this follows because the integral after 20 was bounded in absolute value with the modulus inside. For $`0<q\le8`$ we have $`\Re g_t(q)>0`$ by (5), and for $`8\le u\le20`$,
```math
 J(u)\ge e^{-.031\cdot64}\,8^3/3-420000/\sqrt\lambda>0 .
```
Multiplication of the integrand by $`e^{-s q^2/(2\lambda)}`$ preserves positivity of the full integral by integration by parts. Under the tilt by $`t`$, adding a Gaussian of variance $`s`$ adds precisely that multiplier to the centered characteristic function in the same normalization and increases the tilted mean by $`st`$. This proves the first assertion.

For the numerical position bound, given $`s>0`$ and $`y>0`$ use the unique $`t>0`$ with $`y=K'(t)+st`$. At a contact $`s<K''(t)`$ by the [centered tilt test](gaussian-tilts.md#a-centered-test-with-variance-between-zero-and-one). Thus it remains to bound $`K'(t)+tK''(t)`$ for $`0<t<470`$.

For clarity, the first line of (1) remains valid down to $`t=229`$. In the proof above, the gamma lower estimate on $`w'`$ applies down to $`t=217`$ using $`\lambda>10^4`$ there. For $`t\ge229`$, $`\lambda>19000`$, $`t<2\sqrt\lambda`$ and $`h=200\log\lambda/\lambda<.11`$. The estimates $`w(t-v)-w(t)\le-.49\lambda v`$ for $`v\le12`$ and $`p_t(v)\le\lambda^av^{a-1}e^{-.48\lambda v}/\Gamma(a)`$ still hold, as does the tail bound after $`h`$ since $`t^3e^{4t}\lambda^a12^{a-1}e^{-5.76\lambda}<\lambda^{-40}`$. Finally $`\lambda e^{.057h}\le\lambda+12\log\lambda`$ throughout this range. This verifies the first line without needing to extend the smaller-child moment bounds.

For $`t\ge230`$ take $`u=\pm 1/\sqrt\lambda`$ in the short-increment argument before (2), which uses just this first line. Since $`D/\sqrt\lambda<1`$ there and $`D/\sqrt\lambda<.21`$ for $`t\ge300`$, the elementary inequality $`\cosh z\ge1+z^2/2`$ yields
```math
 K''(t)\le 18\lambda\quad(t\ge230),\qquad K''(t)\le 2\lambda\quad(t\ge300).
```
For $`0\le t\le230`$ stochastic monotonicity under tilting gives
```math
 K''(t)\le\mathbb E_t Y^2
 \le \mathbb E_{230}Y_+^2+\mathbb E_0 Y_-^2
 \le K'(230)^2+K''(230)+2<2.1\cdot10^9 .
```
Here $`\mathbb E_0Y^2\le2`$ follows from the compact moment bound above. Monotonicity for increasing functions follows by comparing the tilted laws by their increasing density ratio. For the remaining ranges use (2) above 390 and the two preceding bounds below it. In full, the elementary bounds on $`\lambda`$ and $`K'`$ give
```math
 \begin{array}{c|c|c}
 t & K'(t)\ \text{below} & K''(t)\ \text{below}\\ \hline
 [0,230] &45000&2.1\cdot10^9\\
 [230,300]&1.8\cdot10^6&3.3\cdot10^7\\
 [300,390]&2.4\cdot10^8&4.8\cdot10^8\\
 [390,470]&1.84\cdot10^{10}&2.76\cdot10^9
 \end{array}
```
Each row gives $`48(K'(t)+tK''(t))<7\cdot10^{13}`$. Together with the [Gaussian window](gaussian-window.md), this places every possible right-hand contact for $`12\le a\le a_*`$ and positive smoothing variance in the finite position interval $`(31,7\cdot10^{13})`$ in the $`Z`$ scale. It does not determine the sign throughout that interval.

## Scalar checks

The [auxiliary verifier](../scripts/check_beta_right_cutoff.py) checks numerical constants in the inequalities above using Arb. Run `python3 scripts/check_beta_right_cutoff.py` with assertions enabled and compare with the [recorded output](../results/beta-right-cutoff.txt). The reductions to the scalar estimates are analytic. The argument also uses the [transition calculation](beta-transition.md) for the untilted characteristic function.
