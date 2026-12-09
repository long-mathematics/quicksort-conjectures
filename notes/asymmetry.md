# How the two sides of the Quicksort density compare

**Research note · 8 December 2026.** This computer-assisted argument builds on [Paper 4](../output/pdf/quicksort-shape.pdf). Both arguments await independent review. This note is separate from the submitted manuscript.

Let $`Z`$ be the limiting centered comparison count per key, with density $`f`$, distribution function $`F`$, mode $`m`$ and median $`b`$. The [fixed-point characterization of Fill and Janson](https://arxiv.org/pdf/math/0005236#page=2) specifies the law exactly. Its geometry admits another description.

**Draw any horizontal line between zero and the peak. The left side of the curve is steeper at the two points of equal height.** More precisely, if $`x<y`$ and $`f(x)=f(y)`$, then
```math
 f'(x)>-f'(y)>0.
```
Consequently, as the line descends, the right endpoint travels faster than the left endpoint. The midpoint of the horizontal segment moves strictly right. The same holds as one widens an interval with equal probabilities in the two excluded tails.

## What changes at the mean

![Right minus left. The density difference crosses zero at 1.02743. The tail probability difference crosses earlier at 0.61720 and reaches its maximum at 1.02743.](../output/figures/quicksort-asymmetry.png)

At distance $`t>0`$ from the mean, define
```math
 D(t)=\Pr(Z>t)-\Pr(Z<-t),\qquad d(t)=f(t)-f(-t).
```
Each difference switches exactly once from negative to positive. The two thresholds differ because $`D'(t)=-d(t)`$. The density crossing is where the right tail has its largest probability advantage, about 5.03 percentage points.

| Quantity | Certified open interval |
|---|---|
| Left inflection point | (−0.80864458613, −0.80864458612) |
| Mode, from Paper 4 | (−0.27163555741, −0.27163555740) |
| Median | (−0.09067376556, −0.09067376555) |
| Right inflection point | (0.28798206414, 0.28798206415) |
| Positive zero of $`D`$ | (0.61719622416, 0.61719622417) |
| Positive zero of $`d`$ | (1.02742801294, 1.02742801295) |

The inflection count uses Paper 4, Section 6. The [new checks](../scripts/check_asymmetry.py) locate the roots by signs at the displayed endpoints. The global crossing counts follow below.

## Proof for every center of reflection

Write $`\ell=\log f`$, $`K(t)=\log\mathbb E e^{tZ}`$, $`\mu=K'`$ and $`k(s)=K(-s)`$. We use the following bounds from [Paper 4](../papers/shape/main.tex), Sections 1–6.

```math
\begin{aligned}
 &\ell''<0,\qquad -0.272<m<-0.27,\qquad f(m)>0.6,\\
 &s k''(s)<0.583\quad(s>0),\qquad
 k(s)\le s(0.56\log s-0.22)\quad(s\ge16),\\
 &K(2)<1.7,\qquad \mu(r)>2e^r/r-2r-4\quad(r\ge6.5).
\end{aligned}
```

The only new interval inequality needed for the qualitative result is
```math
 \ell'''(x)>0\qquad (-17/8\le x\le9).
```

### The tails

If a log-concave density has log derivative at most $`-a<0`$ at $`q`$, its mean is at most $`q+1/a`$. Indeed, shifting any argument above $`q`$ to the right by $`v\ge0`$ multiplies the density by at most $`e^{-av}`$. Integrate first over the argument and then over $`v`$ to bound the expected positive part of $`X-q`$ by $`1/a`$. Apply this observation to the density $`e^{rx-K(r)}f(x)`$, whose log derivative is $`r+\ell'`$ and whose mean is $`\mu(r)`$.

Take any pair $`-z<w`$ and set
```math
 u=\log\max(1,w/9),\qquad s=16+2u,\qquad r=6.5+2u.
```
Integration gives $`s k'(s)-k(s)=\int_0^s v k''(v)\,dv<0.583s`$. Hence
```math
 k'(s)<0.56\log s+0.363<1.92+u.
```
Also $`2e^r/r>204e^u`$ since $`1+2u/6.5\le e^u`$. Thus $`\mu(r)>204e^u-17-4u>w+2`$. Applying the mean bound at $`w`$ with $`a=1/2`$ gives
```math
 -\ell'(w)<7+2u.
```
If $`z\ge17/8+u`$, then $`\mu(-s)=-k'(s)>-z+1/5`$. Use the tilt $`-s`$ and $`a=5`$ at $`-z`$ to obtain
```math
 \ell'(-z)>11+2u,\qquad \ell'(-z)+\ell'(w)>4.
```

### Comparing equal heights

Fix $`c\in\mathbb R`$ and put $`H_c(t)=\ell(c+t)-\ell(c-t)`$ for $`t\ge0`$. Suppose $`H_c(t)=0`$ at some $`t>0`$ and write $`-z=c-t`$ and $`w=c+t`$. Strict unimodality gives $`-z<m<w`$. We prove $`H_c'(t)=\ell'(-z)+\ell'(w)>0`$.

* If $`z\ge17/8+u`$, the tail comparison applies.
* Otherwise, if $`w\le9`$, then $`u=0`$ and the segment is in the certified interval. For $`0<v\le t`$, $`H_c''(v)=\ell''(c+v)-\ell''(c-v)>0`$. Its derivative at $`t`$ strictly exceeds the zero slope of the chord from 0 to $`t`$.
* The remaining case has $`w=9e^u>9`$ and $`z<17/8+u`$. By monotonicity on $`[w-1,w]`$ and the exponential moment at 2,
```math
 f(w)\le\Pr(Z\ge w-1)\le\exp(1.7-2(w-1)).
```
Concavity, equal heights and $`f(m)>0.6`$ give
```math
 (z+m)\ell'(-z)\ge\ell(m)-\ell(w)>2w-4.3
 >(15/8+u)(7+2u).
```
The last inequality uses $`e^u\ge1+u+u^2/2`$. Since $`0<z+m<15/8+u`$, this proves $`\ell'(-z)>7+2u>-\ell'(w)`$.

Multiplying by the common height proves the asserted slope comparison. Equivalently, the two inverse branches of the density have derivatives of unequal absolute value, with the larger one on the right.

### Counting crossings

Every positive zero of $`H_c`$ crosses upward, so there is at most one. For fixed $`c`$, eventually $`z=t-c\ge17/8+\log\max(1,(t+c)/9)`$, so $`H_c'>4`$ eventually and $`H_c(t)\to+\infty`$. Since $`H_c'(0)=2\ell'(c)`$, there is exactly one positive zero for $`c>m`$ and none for $`c<m`$. At $`c=m`$ the central convexity argument gives positivity for small $`t>0`$, so there is no positive zero there either.

In fact for every $`c\le m`$ the ratio $`f(c+t)/f(c-t)`$ increases strictly in $`t>0`$. For $`c=m`$ use central convexity until $`t-m=17/8`$, then the tail comparison with $`w=t+m\le z=t-m`$. Here $`z\ge17/8+\log\max(1,z/9)`$ throughout that last range. For smaller centers $`H_c'(t)\ge H_m'(t)`$ by the decrease of $`\ell'`$.

Set $`D_c(t)=\Pr(Z>c+t)-\Pr(Z<c-t)`$. This is the integral from $`t`$ to infinity of $`f(c+v)-f(c-v)`$. For $`c\le m`$ it is positive, so $`m<b`$. For $`c>m`$ it increases strictly up to the density crossing and then decreases strictly to zero. Since $`D_c(0)=1-2F(c)`$, it follows that

* for $`c\le b`$, $`D_c(t)>0`$ at every $`t>0`$,
* for $`c>b`$, it crosses once from negative to positive, strictly before the density crossing.

Centering gives $`\int_0^\infty D_0(t)\,dt=\mathbb E Z=0`$, so $`b<0`$. This proves both assertions about the mean.

## Quantiles, moments and centers

Write $`Q=F^{-1}`$. At $`x=Q(p),\ y=Q(1-p)`$ for $`0<p<1/2`$, the tail difference about $`c=(x+y)/2`$ vanishes at $`(y-x)/2`$. This precedes the density crossing. Hence $`f(x)>f(y)`$ and
```math
 \frac{d}{dp}\frac{Q(p)+Q(1-p)}2
 =\frac12\left(\frac1{f(x)}-\frac1{f(y)}\right)<0.
```
Thus every equal-tail interval extends farther to the right of the median, with a strictly increasing midpoint as coverage grows.

There is also a continuum of centers. For $`p>-1`$ define
```math
 J_p(c)=\int_0^\infty t^{p-1}\big[f(c+t)-f(c-t)\big]\,dt.
```
The cancellation at zero makes this finite. For every $`p`$ it has a unique zero $`c_p`$. These zeros increase strictly and continuously from $`m`$ to infinity as $`p`$ runs from $`-1`$ to infinity, with $`c_1=b`$ and $`c_2=0`$. For $`p\ge1`$ this is **true positive skewness** in [Kovchegov's sense](https://arxiv.org/abs/2009.10305). The argument below uses the same single-crossing principle. Negative indices here refer only to the displayed integral.

Indeed $`J_p(c)/f(c)`$ decreases strictly in $`c`$ because each ratio $`f(c+t)/f(c)`$ decreases and $`f(c-t)/f(c)`$ increases. For $`p\ge1`$ a zero exists by minimizing $`\mathbb E|Z-c|^p`$, whose derivative is $`-pJ_p(c)`$. At any zero the center exceeds $`m`$. If $`A`$ is the corresponding positive density crossing, then for $`q>p`$
```math
 J_q(c)-A^{q-p}J_p(c)=
 \int_0^\infty t^{p-1}(t^{q-p}-A^{q-p})[f(c+t)-f(c-t)]\,dt>0.
```
The reversed comparison at $`b`$ gives $`J_p(b)<0`$ for $`-1<p<1`$, whereas $`J_p(m)>0`$. This gives existence also there and strict ordering throughout. It implies in particular that every odd moment of order at least three is positive.

Joint continuity follows by domination on compact parameter sets using smoothness and rapid decay. The strict sign on either side of the zero gives continuity of the centers. As $`p\downarrow-1`$, $`(p+1)J_p(c)\to2f'(c)`$ by Taylor expansion at zero, forcing $`c_p\to m`$. For any fixed $`c>m`$, the positive integral on $`[A+1,A+2]`$ eventually outweighs the entire negative part on $`[0,A]`$, so $`c_p\to+\infty`$.

## A conjecture about log curvature

**Conjecture.** The function $`-\ell''`$ is strictly decreasing with $`\ell'''(x)>0`$ on the whole real line. In other words, the log density bends most sharply on the left and flattens progressively toward the right.

The certificate gives the stronger alternating signs $`\ell'''>0,\ \ell^{(4)}<0,\ \ell^{(5)}>0`$ throughout $`[-17/8,9]`$. This pattern fails at the next order, since $`31<\ell^{(6)}(-3/20)<32`$. The reflection theorem does not require any global sign conjecture.

The positive tail also satisfies $`\ell'''(x)\sim x^{-2}`$. To see this, use [Paper 4, Sections 8.1–8.2](../papers/shape/allorders.tex) with $`M=2e^t/t`$, $`a=1-1/t`$, $`B=1-2/t+2/t^2`$ and $`x=\mu(t)\sim M`$. The density of the centered tilt scaled by $`\sqrt M`$ is
```math
 g_t(v)=\phi_a(v)-\frac{B}{6\sqrt M}\phi_a'''(v)+O(t/M)
```
with three derivatives near zero, where $`\phi_a`$ is the centered Gaussian density of variance $`a`$. Since $`\phi_a'''/\phi_a=3v/a^2-v^3/a^3`$, taking logs gives $`(\log g_t)'''(0)=B/(a^3\sqrt M)+O(t/M)`$. Rescaling multiplies this by $`M^{-3/2}`$ and the linear tilt has no effect. This asymptotic gives no explicit threshold. The gaps beyond the certified interval remain open here.

### A left-tail bound on intervals of decreasing log curvature

For every fixed $`h_0>0.583\log(0.583/0.521)=0.06555085\ldots`$ there is an $`X_0`$ such that
```math
  \int_{-X-h}^{-X}\ell'''(z)\,dz>0 \qquad(X\ge X_0,\ h\ge h_0).
```
Thus every sufficiently far-left interval of length $`0.066`$ contains a point with $`\ell'''>0`$.

Indeed set $`r=-\ell''`$. [Paper 4's dual saddle](../papers/shape/dual.tex) gives $`r(-X)\sim s(X)/v(s(X))`$, with $`s=I'(X)`$, $`s'=s/v(s)`$ and $`0.521\le v\le 0.583`$. Integration gives $`s(X+h)/s(X)\ge e^{h/0.583}`$. Taking the ratio of the two curvature equivalents yields
```math
  \frac{r(-X-h)}{r(-X)}
  \ge (1-o(1))\frac{0.521}{0.583}e^{h/0.583}.
```
The error tends to zero uniformly for $`h\ge0`$, since both arguments of the equivalents have absolute value at least $`X`$. For $`h\ge h_0`$ the right-hand side eventually exceeds one. The integral in the assertion is exactly $`r(-X-h)-r(-X)`$.

## Verification

Use the [Paper 4 dependencies](../papers/shape/REPRODUCE.txt) and run from the repository root.

```sh
python3 scripts/check_asymmetry.py
```

The script regenerates the frequency panels and reuses the quadrature of [Section 6](../papers/shape/orders.tex). The original verifier should also be run to check the underlying results. A trusted existing directory containing `m3600` and `pan/` can be passed with `--panels`. See the [recorded output](../results/asymmetry.txt). To redraw the illustration run `python3 scripts/plot_asymmetry.py` with NumPy, Lato and Inkscape installed. Plotting uses floating point and is separate from the proof.

For $`g=\pi f`$, the degree-72 local Taylor enclosures of the derivatives $`g^{(j)}`$ have error at most $`10^{-16}/120^{9-j}`$. For each derivative we add its error ball to the constant coefficient. This gives a pointwise enclosure even if the true error varies with the argument. Recenter on dyadic subintervals and evaluate the polynomials for $`P_n=g^n\ell^{(n)}`$ using
```math
 P_n=g^{n-1}g^{(n)}-\sum_{j=1}^{n-1}
 \binom{n-1}{j-1}P_j g^{(n-j)} g^{n-1-j}.
```
This follows by differentiating $`g'=g\ell'`$. Strict signs on the resulting closed intervals certify the entire range.

For the distribution function use
```math
 F(x)=\tfrac12-\frac1\pi\int_0^\infty
 \frac{\operatorname{Im}(e^{-ixy}\psi(iy))}{y}\,dy,\qquad
 \psi(z)=\mathbb E e^{zZ}.
```
This follows by integrating the damped sine kernel with factor $`e^{-\epsilon y}`$ to obtain $`\arctan((Z-x)/\epsilon)`$, then passing to the limit. The finite first moment controls the integrand at zero and the certified Fourier bound controls infinity.

For $`|x|\le2`$ the analytic continuation of the integrand is $`[h(z)-h(-z)]/(2iz)`$ for $`h(z)=e^{-ixz}\psi(iz)`$, with a removable singularity. On each radius-two circle about a unit panel midpoint, $`|z|\ge1/2`$ and $`|h(\pm z)|\le e^6`$ by the real moment bounds. The same Gauss–Legendre estimate as in Paper 4 therefore costs at most $`4\cdot120\cdot2e^6/4^{128}`$. Every quadrature node exceeds $`10^{-4}`$, so substitution costs at most $`2\cdot120\cdot10^{-41}10^4`$. The discarded tail costs at most $`10^{-18}/120^{10}`$ by the ninth weighted Fourier bound. The sum is below $`10^{-30}`$ before division by $`\pi`$.
