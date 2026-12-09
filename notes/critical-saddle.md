# Global log-concavity at the critical symmetric beta split

**Computer-assisted theorem.** Let $`U\sim\mathrm{Beta}(a,a)`$, $`H=-U\log U-(1-U)\log(1-U)`$, $`\mu=\mathbb EH`$ and $`X_a`$ be the centered split-tree path-length limit with toll $`1-H/\mu`$. Write $`Y=\mu X_a`$, let $`Z=48Y`$ have density $`f_a`$, and set $`\ell_a=\log f_a`$. For every $`|a-12.0094953987258|\le10^{-13}`$,
```math
 \ell_a''(x)<-7.3\cdot10^{-9}\qquad (1449\le x\le2100000).
```
In particular the [critical parameter](beta-transition.md) $`a_*`$ is the **largest symmetric beta parameter with a globally log-concave limiting density**. Its log density is strictly concave on the whole line. Its curvature is strictly negative except at the single point $`|x_*-5.622817253485|<2\cdot10^{-11}`$, where $`\ell''=\ell'''=0`$ and $`\ell^{(4)}<0`$. The density has a unique mode.

For $`12.0094953987257\le a<a_*`$ the log curvature is everywhere strictly negative. For parameters in the bracket above $`a_*`$ there is exactly one interval of positive curvature, bounded by the two simple zeros of the local crossing. Whether every $`0<a<a_*`$ has global log-concavity remains open. The definition of the limiting law follows [Broutin and Holmgren, Theorem 2.1](https://doi.org/10.1214/11-AAP812).

## Signed inversion and the comparison transform

Use entropy units for the rest of the proof. Write $`M(z)=\mathbb E e^{zY}`$, $`K(t)=\log M(t)`$, $`C_t(y)=M(t+iy)/M(t)`$, $`d=\mu/a`$, $`c=\psi(a+1)`$, $`P^a=\Gamma(2a+1)/\Gamma(a+1)`$ and $`n(t)=Pe^{dt}/t`$. For the density $`f_t`$ of the law tilted by $`e^{tY}`$ and any spatial point $`s`$, set
```math
 I_j(t,s)=\Re\int_0^\infty q^j e^{-iqs/\sqrt n}C_t(q/\sqrt n)\,dq
 \qquad(j=0,2).
```
Inversion gives $`\pi\sqrt n\,f_t(s)=I_0(t,s)>0`$ and $`\pi n^{3/2} f_t''(s)=-I_2(t,s)`$. Undoing the tilt subtracts an affine function from the log density. If $`I_2>0`$ and $`\int_0^\infty|C_t(q/\sqrt n)|\,dq<B`$, then
```math
 \ell_a''(48s)=\frac{1}{48^2}\left(\frac{f_t''(s)}{f_t(s)}
        -\left(\frac{f_t'(s)}{f_t(s)}\right)^2\right)
 < -\frac{I_2(t,s)}{48^2 n B}.
```
Positivity and the Fourier regularity used here follow from the [density proof](split-shape.md). Absolute convergence for the differentiated inversion also follows from the bounds below.

Choose a real analytic function $`J`$ on positive tilts by prescribing its derivative. Its continuation to the right half-plane uses the principal branches.
```math
 J'(z)=n(z)-dz-\log P+c-1+\frac{(a+1)d}{2}
       -\frac{3a-1}{2z}
       +\sum_{j=0}^{21}c_j T_j\!\left(\frac{2z-317}{171}\right).
```
The 22 decimal rationals are given in the [model file](../scripts/critical_saddle_model.py). Their purpose is to approximate the true transform accurately enough that a sign survives signed inversion. Only the validated error enters the proof. Fix $`\widehat M(z)=M(83)\exp(J(z)-J(83))`$. We use two estimates on its error,
```math
 \frac{|M(t+iy)-\widehat M(t+iy)|}{\widehat M(t)}
 <\begin{cases}
 4.7\cdot10^{-9} & 78\le t\le86,\\
 2.38\cdot10^{-8} & 86\le t\le235 ,
 \end{cases}\qquad |y|\le8.
```
The first is proved below. For the second, the [split residual proof](critical-saddle-residual.md) inserts the approximation for the larger child in the exact split equation. It bounds the integrated defect on 76 overlapping disk neighborhoods by complex quadrature, and controls propagation under the true smaller-child law. Each application decreases the proposed bound on the error by more than the local defect. Separate estimates cover the [omitted contour pieces](critical-contour-remainders.md). We allow $`\epsilon=4\cdot10^{-8}`$ for inversion.

## Starting the comparison from the exact moments

Set $`a_0=12.0094953987258`$ and write $`J_0`$ for the comparison function at that parameter. For an arbitrary real parameter $`a`$ in the bracket first consider
```math
 E_a(z)=M_a(z)-M_a(83)e^{J_0(z)-J_0(83)} .
```
At each of five Chebyshev parameter nodes, generate the exact Taylor coefficients of $`M_a`$ through degree 1740, enclosed with ball arithmetic. On the disk of real diameter $`[-64000,96]`$ use $`w=z/(A-pz)`$, $`A=2\cdot96\cdot64000/(64000+96)`$, $`p=(64000-96)/(64000+96)`$. The analytic function $`e^{0.32z}M_a(z)`$ has modulus below $`B=\exp(591+0.32\cdot96)`$ there by the left variance envelope and the real split upper grid at spacing $`1/64`$. Consequently its Taylor polynomial in $`w`$ has truncation error at most $`B|w|^{1741}/(1-|w|)`$. The [finite-inversion proof](critical-right-finite.md) derives the moment recursion, the disk bound and the following parameter interpolation estimates. The cardinal polynomials have total absolute value at most 3. For the transform the interpolation error is at most $`6\cdot10^{-30}\exp(K_{\rm up}(\Re z)+10^{-4}|z|^2)`$ on the seed disks used here. Apply these facts to both terms of $`E_a`$, forming their signed difference at each parameter node before enclosing its interpolant.

Let $`m`$ be the midpoint of the middle node's real transform approximation at 83. The same estimates verify $`|M_a(83)/m-1|<10^{-7}`$. Tile $`[78,86]+i[0,8]`$ by squares of side $`1/2`$, centered at $`t+iy`$. At a displacement $`w`$ from that center bound
```math
 F(w)=\frac{e^{-J_0'(t)w}E_a(t+iy+w)}{m e^{J_0(t)-J_0(83)}} .
```
On the disk $`|w|\le3`$, convexity bounds $`K_a(t+\Re w)-J_0'(t)\Re w`$ by its values at the two real endpoints. The candidate has the same property there because $`J_0''`$ is positive on the real axis and $`\Re J_0(t'+iy')\le J_0(t')`$ on these disks. The latter inequality follows by integrating $`\Re J_0''>0`$ twice in the vertical direction, as checked below. These bounds and the real transform grid give an upper bound $`D`$ for $`|F|`$. Sample on the 56 roots of $`w^{56}=r^{56}`$ with $`r=0.55`$ and take the largest enclosed modulus $`P_s`$. For $`b=0.354`$ the cell lies inside $`|w|\le b`$. The discrete Fourier coefficient identity and Cauchy's Taylor bound give
```math
 |F(w)|\le \frac{P_s}{1-b/r}
 +\frac{D(r/3)^{56}}{(1-(r/3)^{56})(1-b/3)}
 +\frac{D(b/3)^{56}}{1-b/3}.
```
See the [circle interpolation calculation](small-tilted-frequency-tail.md). Real convexity of $`J_0`$ converts this estimate to $`|E_a(z)|/(m e^{J_0(\Re z)-J_0(83)})<4.637264\cdot10^{-9}`$ on every cell. To replace $`J_0`$ by $`J_a`$, the verifier differentiates the explicit formula for $`J_a'`$ in $`a`$ and bounds $`|\partial_aJ_a'(z)|<30`$ throughout the seed rectangle. Integration along the segment from 83, of length less than 10, costs at most $`3\cdot10^{-11}`$ in the exponent. Using $`|\widehat M_a(t+iy)|\le\widehat M_a(t)`$ and the real normalizer comparison gives the asserted seed bound. Conjugacy supplies negative frequencies.

## The omitted Fourier integral

Write $`H(t)=\int_8^\infty y^2|C_t(y)|\,dy`$. We claim $`n(t)^{3/2}H(t)<17`$ for $`93\le t\le235`$. On $`65\le t\le100`$ use the [cutoff-8 bound](small-tilted-frequency-tail.md) $`H(t)<0.047`$ and $`0.047n(100)^{3/2}<17`$. For $`100\le t\le235`$ let $`p_t(v)`$ denote the normalized smaller-child posterior density on $`0<v<t/2`$ with large-child tilt $`t-v`$. The [deformed split contour](tilted-fourier-tail.md#repeated-contour-substitutions) yields
```math
 H(t)\le V(t)+\rho(t)\,\mathbb E_t H(t-v),\qquad
 \rho(t)=(1+64/t^2)^{-6}.
```
Here $`t-v\ge50>2(a-1)`$, so the additional horizontal phase ratio has modulus at most one. To bound $`V`$ and the contribution with $`t-v<65`$, set $`U=10^{12}`$. Uniformly for $`0\le s\le117.5`$ and $`k=0,1,2`$,
```math
 \int_0^\infty y^k|C_s(y)|\,dy<2 U^{k+1}.
```
Indeed the [untilted envelope](early-right.md) is $`2e^{-10^{-4}|y|}`$. Apply three lines to $`M(z)\exp((z-iy)^2)`$ on $`0\le\Re z\le236`$ and use $`K(236)\le236(n(236)+3)`$ from the [tilted mean bound](right-mean.md). For $`y\ge U`$, the exponent including the prefactor is below $`0.000049 U-0.00005 y\le-10^{-6}y`$. Its three elementary moment integrals above $`U`$ are less than one. On $`[0,U]`$ use $`|C_s|\le1`$. The same strip argument with a smaller positive decay rate gives uniform integrability up to tilt 235.

The vertical convolution estimate after normalization gives
```math
 V(t)\le8(4/3)^6\,4U^3 e^{2K(t/2)-K(t)}.
```
The exponent decreases with $`t`$ by convexity. On $`t-v<65`$, both child tilts are less than 65 and $`t<130`$. The real split integral gives $`\Pr_t(t-v<65)\le\exp(0.68\cdot130+2K(65)-K(100))`$. Using the real upper and lower grids, the sum of $`V`$ and the escaping horizontal contribution is below $`7.39\cdot10^{-147}`$.

For the retained part use $`n(t)/n(t-v)\le e^{dv}`$ and $`3d/2<0.085`$. The verifier bounds
```math
 n\,\mathbb E_t[v e^{0.085v}]<18.
```
In detail, write $`h=0.085`$, $`x=nv`$ and $`\phi_a(x)=x^{a-1}e^{-x}/\Gamma(a)`$. On $`v\le12`$ the [posterior gamma estimate](right-mean.md#upper-tangent) bounds the integrand by
```math
 x\phi_a(x)\exp\big((x(\log x-c+0.021+h)+0.0285x^2)/n\big)\,dx .
```
Use upper rectangles of width $`0.01`$ up to $`x=144`$, taking the positive part of the log factor and $`n\ge48`$ in the resulting nonnegative exponent correction. From 144 to $`12n`$ use $`x^{a+12}e^{-0.658x-12(c-0.021-h)}/\Gamma(a)`$ and the tangent to its logarithm at 144. On $`v\ge12`$ the posterior density decreases, by convexity of $`(a-1+v)\log v+K(v)`$ on $`[12,\infty)`$. Bound the weighted integral by $`nt^2e^{ht/2}p_t(12)`$, then use $`t<5n`$ and the preceding gamma estimate for the unweighted density at 12. This gives an upper bound proportional to $`n^{a+15}\exp[-(12-0.0285\cdot144-5h/2)n]`$ which decreases for $`n\ge48`$. Together the three estimates give an upper bound below 14.523.

At a first contact with $`n^{3/2}H=17`$, the retained contribution divided by 17 is at most
```math
 \rho(t)\mathbb E_t e^{0.085v}
 \le\frac{1+1.54/n}{1+1.8/n}<1-0.24/n .
```
Indeed $`e^{hv}-1\le hv e^{hv}`$, and $`n(t)/t^2`$ increases for $`t\ge100`$. The denominator follows by Bernoulli's inequality at tilt 100. Multiplying the bound on the vertical and escaping terms by $`n^{3/2}`$ costs less than the saved $`17\cdot0.24/n`$, since $`n<50000`$. This proves the claim by continuity.

## Positive signed integral and coverage of space

Direct interval evaluation on half-unit boxes gives, for $`93\le t\le235`$ and $`|y|\le8`$,
```math
 0.035 n<\Re J''(t+iy)<0.057 n,\qquad |J'''(t+iy)|<0.0032n.
```
The same check gives $`\Re J''>0`$ for $`74\le t\le236`$, $`|y|\le12`$. Let $`\Delta=J(t+iy)-J(t)-iyJ'(t)`$ and $`q=\sqrt n\,y`$. The real part of $`\Delta`$ lies between $`-0.057q^2/2`$ and $`-0.035q^2/2`$ by integrating $`J''`$ twice. Taylor's third-order remainder gives $`|\Im\Delta|\le0.0032q^3/(6\sqrt n)`$. At $`s=J'(t)`$ the in-band comparison integral has the lower bound
```math
 \int_0^{20} q^2 e^{-0.057q^2/2}\,dq
 -\frac{(0.0032/6)^2}{2n}\int_0^\infty q^8e^{-0.035q^2/2}\,dq .
```
This follows from $`\cos v\ge1-v^2/2`$ and $`20<8\sqrt n`$. At the final tilt we also take $`s=J'(235)+u`$, $`0\le u\le2`$, adding $`2q/\sqrt n`$ to the absolute phase bound before squaring it. The positive integral exceeds 91.81970. The phase costs are below 1.862565 and 0.876671, respectively. Thus this choice of center and the entire endpoint extension have the same lower bound.

Work temporarily in units $`\widehat M(t)`$. Integrating the in-band error costs at most $`\epsilon n(235)^{3/2}8^3/3<55.345`$. The absolute cost of the exterior is below $`17(1+\epsilon)`$. The signed integral retains a margin greater than 17.61. Dividing by $`M(t)/\widehat M(t)\le1+\epsilon`$ gives $`I_2>17`$. For the zeroth absolute moment the Gaussian majorant, the in-band error and the exterior second-moment estimate give
```math
 \int_0^\infty |C_t(q/\sqrt n)|\,dq
 \le\frac{\sqrt{\pi/0.07}+8\epsilon\sqrt n}{1-\epsilon}
       +\frac{17}{64n}<7 .
```
These are bounds on the complete signed inversion at every position in the tilt coverage.

Finally $`48J'(93)<1449`$. Since $`J''>0`$, the centers sweep continuously from there to $`48J'(235)`$ and the last tilt covers the extension up to $`48(J'(235)+2)`$. This upper endpoint exceeds $`48K'(235)`$ by the [real mean enclosure](right-mean.md). For $`235\le t\le238`$ the [existing far-right inversion](early-right.md#four-successive-inversion-estimates) gives $`I_2(t,K'(t))>80-68.395>11`$ and the envelope $`\min(1,8010/q^4)`$ gives a zeroth absolute moment below 13 by splitting at $`q=10`$. The real mean enclosure also gives $`48K'(238)>2100000`$. Since $`K'`$ increases continuously and $`n(t)<50000`$ throughout, the two bounds yield
```math
 \ell_a''(x)<-\frac{1}{48^2\cdot50000}
              \min\left(\frac{17}{7},\frac{11}{13}\right)<-7.3\cdot10^{-9}
```
on the stated interval. The [left half-line](critical-left-inversion.md), [central windows](critical-window.md), [finite right panels](critical-right-finite.md) and [far-right half-line](early-right.md) cover its complement. The [local crossing theorem](beta-transition.md) supplies the unique curvature zero and positive curvature somewhere for every $`a>a_*`$. A single isolated zero of a continuous nonpositive second derivative leaves the log density strictly concave. Integrability then gives a unique mode. The [window uniform in the parameter](beta-window.md) controls the central sign outside the local crossing on the entire bracket, giving both the strict sign below $`a_*`$ and the single positive interval above it. Gaussian convolution gives strictly negative log curvature at every point for each positive smoothing variance, by the [strict smoothing lemma](gaussian-criterion.md).

## Reproduction

Use Python with python-flint 0.9.0 and assertions enabled. The three commands run from the repository root. The first two accept fewer workers.

```sh
python3 scripts/check_critical_saddle.py --jobs 12
python3 scripts/check_critical_saddle_residual.py --jobs 12
python3 scripts/check_critical_contour_remainders.py
```

The recorded outputs give the [seed and inversion margins](../results/critical-saddle.txt), [76-disk residual](../results/critical-saddle-residual.txt) and [contour estimates](../results/critical-contour-remainders.txt). The standalone checks regenerate their moment inputs. The argument also uses the earlier estimates cited above. These repository proofs await independent review.
