# An explicit range of positive entropy rank gaps

**Research note · 8 December 2026.** Computer-assisted proof awaiting independent review. The number of trees in a comparison is $`N=n+1`$. We use the [finite-tree counting experiment](entropy-ranks.md), the [deletion test](rank-deletion.md), and the [local threshold](beta-transition.md) $`12.0094953987257<a_*<12.0094953987259`$.

**Theorem.** Uniformly for $`12\le a\le a_*`$, the following hold.

* For **every** $`960\le n\le999\,999\,999`$, the expected counts in the finite-tree test are strictly concave in rank. Equivalently, all rank probabilities increase strictly. Depth $`n^2`$ works, as does any depth $`d\ge200n`$.
* For **every** $`N>10^9`$ the same strict gap holds from count $`k-1`$ to $`k`$ whenever
```math
 \min(k,N-k)\ \ge\ \max(16,\,5\cdot10^{-12}N).
```
* For the limiting law, all the infinitesimal gaps $`g_{N,k}`$ in the deletion test are strictly positive for $`2\le N\le10^9`$ and for the indicated ranks above that size. The proof also gives the sign for a whole interval of positive head starts.

The same finite range also passes at $`a=12.0094953987259`$, where log-concavity provably fails. The final section proves this explicitly.

The argument estimates all indices at once. It includes the farthest ranks through a billion trees and uses the full distribution, without assuming any curvature sign outside the previously verified spatial interval. For still larger samples, a thin range of ranks on each side remains uncontrolled. This is a finite lower bound on the size of a possible witness to failure in the deletion test. It does not establish global log-concavity.

## A common integral for finite and infinitesimal head starts

Take $`X=-48Y_a=-Z_a`$ with density $`f`$, distribution function $`F`$, quantile $`Q`$ and score $`r=(\log f)'`$. The reversal is because we rank **entropy**. Centering cancels from the comparisons. A head start $`1/n`$ in the entropy test is $`h=48/n`$ in this scale. Write $`B(u)=\binom Nk u^k(1-u)^{N-k}`$ for $`1\le k<N`$ and put
```math
 J_h(u)=\frac{u-F(Q(u)-h)}h,\qquad J_0(u)=f(Q(u)),\qquad
 G_{N,k}(h)=-\int_0^1 B''(u)J_h(u)\,du .
```
For $`h>0`$, $`J_h`$ is the density averaged on $`[Q(u)-h,Q(u)]`$. All $`J_h`$ are nonnegative and vanish at both endpoints. The probability of count $`k`$ minus that of count $`k-1`$ for $`N`$ copies of $`X`$ with head start $`h`$ is exactly
```math
 \frac hN G_{N,k}(h).
```
Indeed in the binomial integral the density ratio is $`1-hJ_h'`$ and the difference of the two binomial probabilities is $`-B'/N`$. Integrate by parts. At zero this gives the corresponding derivative by dominated convergence. Thus $`G_{N,k}(0)`$ is the deletion gap in the scale of $`X`$, equal to the gap for $`-Y_a`$ divided by 48.

We prove the more quantitative inequality
```math
 G_{N,k}(h)>10^{-13N},\qquad 0\le h\le0.05,
 \tag{1}
```
for all stated sizes and indices. The lower bound is deliberately small to make it independent of the rank.

## Bounds on the input density

By the [window proof](beta-window.md) and the [score bounds](gaussian-window.md), on $`[-42,5.75]`$ the score $`r`$ is nonincreasing with $`-23<r<1`$. The probability outside is less than $`8\cdot10^{-14}`$. Use the smaller interval $`[L,R]=[-41.95,5.75]`$ for the variable $`x=Q(u)`$, so that $`x-h`$ stays in the original interval. Put
```math
 p=10^{-13},\quad l=F(L),\quad s=1-F(R).
```
We have $`l,s<p`$. Indeed $`f(L)<10^{-14}`$ and the excluded strip of length $`0.05`$ has density at most $`f(L)`$ by the score sign. Also $`f(5.7)<4\cdot10^{-12}`$ and the density decreases from there to $`R`$.

We need the following height bound on both unknown tails:
```math
 f(x)<9\cdot10^{-11}\qquad(x\notin[-42,5.75]).
 \tag{2}
```
Here is a proof using only the previous Fourier bounds. On an interval of length $`1.4`$ with one endpoint $`x`$, going outwards, approximate the inverse Fourier integral up to frequency 29 by its degree 34 Taylor polynomial about the midpoint. The window estimate $`|\phi(t)|\le240e^{-2.04t}`$ on $`[0,29]`$ and omitted integral less than $`10^{-21}`$ give uniform error at most
```math
 E=10^{-21}+\frac{240}{2.04\pi}(0.7/2.04)^{35}.
```
The same bounds give $`\|f\|_\infty<40`$. The reproducing kernel for degree at most 34 on this interval, evaluated at the endpoint in its first variable, has supremum at most $`35^2/1.4`$ and integral of its absolute value at most 35. Indeed expand in shifted Legendre polynomials with squared norms $`1.4/(2j+1)`$ and absolute values at most one. The second estimate is Cauchy–Schwarz using the integral of the squared kernel, $`35^2/1.4`$. Reproduce the polynomial and apply the mass bound to $`f`$. This gives
```math
 f(x)\le (35^2/1.4)\,8\cdot10^{-14}+36E<9\cdot10^{-11}.
```
Consequently $`J_h\le 900p`$ on $`[0,l]\cup[1-s,1]`$, including when the averaging interval meets the short boundary strips.

## Four intervals inside the certified window

On $`l\le u\le 1-s`$ put $`\rho=f(x-h)/f(x)`$, $`x=Q(u)`$. For $`h>0`$,
```math
 J_h'=(1-\rho)/h,\qquad
 -J_h''=\frac{\rho}{h f(x)}[r(x-h)-r(x)]\ge0.
```
The limiting formulas hold at $`h=0`$. At the left endpoint $`|J_h'(l)|\le1`$ since $`0<r<1`$ on $`[L-0.05,L]`$. At the right endpoint $`|J_h'(1-s)|\le23e^{1.15}<73`$.

For each spatial interval $`[A,C]`$ in the table, the middle column encloses the indicated tail probability throughout it. The last column is a strict lower bound for $`\int_{F(A)}^{F(C)}-J_h''(u)\,du`$, simultaneously for $`0\le h\le0.05`$.

| Spatial interval in $`X`$ | Tail probability | Lower bound |
|---|---|---:|
| $`[-29,-28]`$ | $`4.5\cdot10^{-10}<F<1.4\cdot10^{-9}`$ | $`0.004`$ |
| $`[5.2,5.29]`$ | $`1.7\cdot10^{-10}<1-F<1.2\cdot10^{-9}`$ | $`0.3`$ |
| $`[-36,-35]`$ | $`9\cdot10^{-13}<F<4.5\cdot10^{-12}`$ | $`0.003`$ |
| $`[5.54,5.6]`$ | $`9\cdot10^{-13}<1-F<4.5\cdot10^{-12}`$ | $`0.003`$ |

To verify the last column, the integral for $`h>0`$ is $`(\rho(C)-\rho(A))/h`$ with the ratio viewed as a function of $`x`$. Integrating the score gives
```math
 \log(\rho(C)/\rho(A))\ge h\,[r(A)-r(C-0.05)] .
```
Use $`\rho(A)\ge e^{-0.05}`$ on the left and $`\rho(A)\ge1`$ on the right. For $`h=0`$ use continuity. To verify the middle column on the left, integrate the score bounds and use log-concavity on the original window to get
```math
 F(A)\ge f(A)(1-e^{-(A+42)}),\qquad
 F(C)\le 8\cdot10^{-14}+f(C)/r(C).
```
On the right use
```math
 1-F(C)\ge f(C)(1-e^{-23(5.75-C)})/23,\qquad
 1-F(A)\le 8\cdot10^{-14}+f(A)/|r(A)|.
```
All endpoint values and score comparisons are enclosed by the [window verifier](../scripts/check_beta_window.py) on the same 64 parameter subintervals as the Gaussian comparison. Its point data are indexed by $`Z=-X`$, so the score changes sign. See the [output](../results/beta-window.txt).

## Uniform comparison of the binomial weights

Integrate the defining integral for $`G_{N,k}`$ twice by parts **on the central interval only**. This leaves $`\int_l^{1-s} B(-J_h'')`$ and two boundary and exterior contributions. Use the distance $`v`$ in probability from the corresponding endpoint, so $`v=u`$ on the left and $`v=1-u`$ on the right. Write $`m=k`$ or $`N-k`$ respectively, $`t=l`$ or $`s`$, and let $`J`$ denote $`J_h`$ in that coordinate. Put $`b(v)=\binom Nm v^m(1-v)^{N-m}`$. Each such contribution is exactly
```math
 b'(t)J(t)-b(t)J'(t)-\int_0^t b''(v)J(v)\,dv .
 \tag{3}
```
In both size regimes $`Np\le0.02m`$. Hence $`b`$ is increasing through $`p`$. When $`m=1`$, $`b''\le0`$ there. When $`m\ge2`$, $`b''\ge0`$ there, since the first two terms in
```math
 \frac{b''}{b}
 =\frac{m(m-1)}{v^2}-\frac{2m(N-m)}{v(1-v)}
   +\frac{(N-m)(N-m-1)}{(1-v)^2}
```
already have positive sum. In this case $`\int_0^t b''\le b'(p)\le m b(p)/p`$. Since $`J\ge0`$, (3) is at least
```math
 -b(p)\big[D+900m\,\mathbf1_{\{m\ge2\}}\big],
 \qquad D=1\ \text{on the left},\qquad D=73\ \text{on the right}.
 \tag{4}
```

To dominate (4) on each side, use a separate interval from the table. Throughout an interval with probability bounds $`v_0<v<v_1`$,
```math
 \frac{b(v)}{b(p)}
 \ge (v_0/p)^m\exp(-Nv_1/(1-v_1)).
```
For $`N\le10^9`$ the first two intervals give ratios greater than $`1000^m`$ on the left and $`400^m`$ on the right. Their contributions in units of $`b(p)`$ exceed $`0.004\cdot1000^m`$ and $`0.3\cdot400^m`$, respectively. Each beats the corresponding bracket in (4) by more than one, checking $`m=1,2`$ and then using geometric growth.

For $`N>10^9`$ under the stated rank restrictions use the last two intervals. Since $`N\le m/(5\cdot10^{-12})`$, the ratio exceeds $`9^m e^{-0.91m}>3^m`$. For $`m\ge16`$ we have $`0.003\cdot3^m>74+900m`$. Again both contributions dominate with more than one unit to spare. All remaining central contributions are nonnegative. Since $`b(p)\ge p^N`$ on either side, this proves (1).

## Returning to finite entropy counts

The centered entropy in the present scale has variance less than 3000. Indeed the centered toll is bounded by $`48\log 2`$ and the second-moment contraction factor $`q=(a+1)/(2a+1)`$ is at most $`0.52`$. By the [finite-depth coupling](entropy-ranks.md#why-finite-trees-suffice), taking the comparison tolerance $`q^{d/3}`$, the error in any one probability is at most $`3200N q^{d/3}`$. For $`n\ge960`$ and $`d\ge200n`$,
```math
 6400N q^{d/3}\le6400N e^{-40 n}
 < \frac{48}{nN}10^{-13N}.
```
The last quantity is a lower bound for the true gap at $`h=48/n`$ by (1). The strict signs therefore survive truncation. The [counting identity](entropy-ranks.md#the-experiment) proves the assertion about expected counts.

## An explicit failure invisible to a billion ranks

One can say precisely how a finite test can miss the transition. Take
```math
 a_+=12.0094953987259.
```
At this parameter the density **fails** log-concavity, yet (1) still holds at every rank for $`2\le N\le10^9`$. The finite-tree conclusion for $`960\le n\le999\,999\,999`$ holds too. We show this by comparing the small region of positive curvature with an adjacent region of strictly negative curvature.

Write $`c=-x_*`$ for the reflected contact in the current scale and $`\mathcal D(a,x)=\pi^2 f(x)^2 r'(x)=D(a,-x)`$ in the [transition notation](beta-transition.md#1-reduction-to-bounds-on-a-rectangle). Throughout $`a_*\le a\le a_+`$, the window proof and the local parabolic bound give
```math
 \mathcal D(a,x)\le 2\cdot10^{-19}
      -\tfrac12\,10^{-6}(x-c)^2
```
inside the reflected contact window, with strict negativity elsewhere in $`[-42,5.75]`$. Hence positive curvature is possible only within $`10^{-6}`$ of $`c`$. All the verifier point bounds apply through $`a_+`$.

**Score control.** We have $`f\ge5\cdot10^{-8}`$ on $`[-22,0]`$ throughout this parameter interval. At $`a_*`$ this follows from $`r(0)>0`$, monotonicity, and $`f(-22)>10^{-7}`$ from the [Gaussian bounds](gaussian-window.md). At a first parameter where the minimum falls to $`5\cdot10^{-8}`$, the total positive variation of the score on that interval would be bounded by
```math
 \int_{-22}^0[r'(x)]_+\,dx
 \le\frac{2\cdot10^{-6}\cdot 2\cdot10^{-19}}{\pi^2(5\cdot10^{-8})^2}
 <2\cdot10^{-11}.
```
Thus $`r(x)\ge r(0)-2\cdot10^{-11}>-2\cdot10^{-11}`$ throughout. Integration from $`-22`$ contradicts the claimed minimum. This continuity argument also proves the variation bound throughout the parameter interval. Since $`r(-22)<r(-23)-0.005<0.995`$, we have $`|r|<1`$ on $`[-22,0]`$.

**Pairing inside the central integral.** For $`h>0`$ the central contribution is the average over $`0\le t\le h`$ of
```math
 \int_L^R B(F(x))\,\frac{f(x-h)}{f(x)}\,[-r'(x-t)]\,dx .
```
For $`h=0`$ take just $`t=0`$. Fix $`t`$ and let $`p_*=F(c+t)`$. Translate the interval $`|x-c-t|\le10^{-6}`$ by $`+10^{-5}`$ if $`k/N\ge p_*`$ and by $`-10^{-5}`$ otherwise. Call the translated point $`x'`$. The image is disjoint from the original interval and from all four comparison bands. The parabolic bound gives $`\mathcal D(a,x'-t)<-4\cdot10^{-17}`$, more than 200 times the largest possible positive value of $`\mathcal D(a,x-t)`$ in magnitude.

Put $`v=F(x)`$ and $`v'=F(x')`$. The binomial ratio $`B(v')/B(v)`$ is increasing in $`k`$ for a shift to the right and decreasing for a shift to the left. Comparing its logarithm to the value at the real index $`Np_*`$ gives
```math
 \log\frac{B(v')}{B(v)}
 \ge -N D_{\rm KL}(p_*\Vert v')
 \ge -N\frac{(p_*-v')^2}{v'(1-v')},
```
where $`D_{\rm KL}`$ is the Bernoulli relative entropy. The first inequality drops the nonnegative term $`N D_{\rm KL}(p_*\Vert v)`$ and the second uses $`\log z\le z-1`$. Integrating $`|r|\le1`$ for one unit to either side of $`x'`$ gives $`\min(v',1-v')\ge(1-e^{-1})f(x')`$. Also
```math
 |p_*-v'|\le 1.1\cdot10^{-5}e^{1.1\cdot10^{-5}}f(x').
```
For $`N\le10^9`$ the logarithmic ratio is greater than $`-0.31`$. The two density ratios from the head start and the squared density in the curvature denominator together cost at most a factor $`e^{4\cdot10^{-5}}`$ by the same score bound. Thus at every point of adverse sign the translated integrand more than compensates for it. All other points in the pair contribute nonnegatively.

The comparisons in the four table intervals and the exterior estimates use only their own sides of the window and the Fourier and mass bounds. They are unchanged. The pairing therefore restores exactly the lower bound needed for (1) through a billion observations. The [transition certificate](beta-transition.md) gives strict failure at $`a_+`$ independently.
