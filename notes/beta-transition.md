# A local log-concavity threshold for symmetric beta splits

**Research note · 8 December 2026.** Computer-assisted proof awaiting independent review. The threshold below is exact for a specified spatial interval. The conjecture that it is the global threshold is open.

For $`U\sim\operatorname{Beta}(a,a)`$, put $`V=1-U`$, $`H=-U\log U-V\log V`$ and $`\mu=\mathbb E H=\psi(2a+1)-\psi(a+1)`$. Use the [centered split-tree limit](beta-shape.md) $`X_a`$ from [Broutin and Holmgren, Theorem 2.1](https://arxiv.org/pdf/1102.2541#page=6) and set
```math
 Z_a=48\mu X_a,\qquad Z_a\stackrel d=U Z_{a,1}+V Z_{a,2}+48(\mu-H).
```
The copies are independent of one another and of the split. The fixed multiplier 48 is convenient near $`a=12`$. Let $`f_a`$ denote the density of $`Z_a`$, $`g=\pi f_a`$ and
```math
 D(a,x)=g g''-(g')^2=g^2(\log f_a)'',\qquad
 x_0=5.622817253485,\qquad J=[x_0-0.01,x_0+0.01].
```
Primes are spatial derivatives. The density is [positive and analytic](split-shape.md).

**Theorem.** There is exactly one $`a_*`$ in $`[12,12.02]`$ for which $`\max_{x\in J}D(a_*,x)=0`$. It satisfies
```math
 12.0094953987257 < a_* < 12.0094953987259 .
```
At this parameter there is a unique contact point $`x_*`$ in $`J`$, with $`|x_*-x_0|<2\cdot10^{-11}`$. There $`(\log f)''=(\log f)'''=0`$ and $`(\log f)^{(4)}<0`$. For $`12\le a<a_*`$ the log curvature is strictly negative throughout $`J`$. **For every real $`a>a_*`$ the density fails global log-concavity.**

In the original $`X_a`$ scale the contact is between 0.174120717390 and 0.174120717393. A short interval of positive log curvature opens up around the contact as the parameter increases. For $`0<\delta\le4\cdot10^{-5}`$ and $`a=a_*+\delta`$, the two zeros $`x_-<x_*<x_+`$ of $`D`$ in $`J`$ satisfy
```math
 \sqrt{0.15\delta}< |x_\pm-x_*| <\sqrt{2\delta}
```
in the $`Z_a`$ scale. The log curvature is positive precisely between them within $`J`$.

![The local maximum of log curvature rises through zero as the split parameter increases.](../output/figures/beta-transition.png)

The curves use the midpoints of the Fourier enclosures. The horizontal axis shows the offset from $`x_0`$. The [plotting script](../scripts/plot_beta_transition.py) is separate from the sign tests.

**What remains.** The set of globally log-concave parameters has a largest element in $`[1,a_*]`$. Indeed, [Paper 4](../papers/shape/main.tex) gives membership at 1. The [moment criterion](peak-criteria.md) expresses membership by an intersection of closed conditions on finitely many moments, continuous in $`a>0`$ by the recurrence. This proves the assertion by compactness on $`[1,a_*]`$.

We conjecture that the entire set is $`(0,a_*]`$. Proving this would require controlling the rest of the line and the smaller parameters. Even equality of the largest parameter with $`a_*`$ has not been proved. The [separate check at 2](beta2.md) and the [left-tail theorem](beta-left-curvature.md) illustrate the distinction between compact and global assertions.

The [wide-window check](beta-window.md) extends the spatial interval for the parameters from 12 through $`a_*`$. The [Gaussian criterion](gaussian-criterion.md#what-the-gaussian-test-detects-at-the-local-threshold) describes how rapidly the local failure disappears under smoothing. The [tail argument](beta-right-curvature.md) now proves strict negativity on the whole line for parameters in some neighborhood of 1.

The [total rank decrease](transition-singularities.md) has a singularity of at least the size contributed by this contact. The [root response](root-response.md) separates the effects of the split at the root and the parameters below it.

## 1. Reduction to bounds on a rectangle

The [verifier](../scripts/check_beta_transition.py) establishes these inequalities. For a parameter derivative the bound is for almost every $`a`$ at each fixed $`x`$, with local Lipschitz continuity as proved below.
```math
 \begin{array}{lll}
 -4\cdot10^{-6}<D_{xx}<-10^{-6},\quad 3\cdot10^{-7}<D_a<10^{-6} & (12\le a\le12.02,\ x\in J),\\
 D_a(a,x_0)>10^{-7} & (12\le a\le12.75).
 \end{array}
```
Write $`a_-,a_+`$ for the two displayed decimal bounds. The additional tests are
```math
 \begin{aligned}
 D(a_-,x_0)+D_x(a_-,x_0)^2/(2\cdot10^{-6})&<0,\quad D(a_+,x_0)>0,\\
 |D_x(a,x_0)|&<2\cdot10^{-17}\qquad(a_-\le a\le a_+).
 \end{aligned}
```
The first expression bounds the maximum on $`J`$ by completing the square in the upper Taylor parabola. Integrating the parameter inequality shows that $`\max_J D`$ is strictly increasing on $`[12,12.02]`$. This maximum is continuous by joint continuity. The endpoint tests give the unique zero. Strict spatial concavity and the slope bound force the maximizer there to be interior and within $`2\cdot10^{-11}`$ of $`x_0`$. At contact $`D=D_x=0`$, hence $`D_{xx}=g^2(\log f)^{(4)}`$. Above the crossing the positive maximum suffices up to $`12.02`$, and the single test at $`x_0`$ suffices from $`a_+`$ to $`12.75`$. The [continuum moment certificate](beta-continuum.md) handles every larger parameter.

For the square-root bounds integrate the spatial inequalities twice from contact at $`a_*`$, then integrate the parameter inequalities at fixed $`x`$. With $`r=x-x_*`$ this gives
```math
 3\cdot10^{-7}\delta-2\cdot10^{-6}r^2
 <D(a_*+\delta,x)<10^{-6}\delta-\tfrac12\cdot10^{-6}r^2.
```
The upper bound is negative at the ends of $`J`$ and the lower bound is positive at the contact point. Strict concavity gives the two zeros and the distance estimates.

## 2. Interpolation in the split parameter

Write $`\phi_a(t)=\mathbb E e^{itZ_a}`$. We need accurate enclosures on $`[0,L]`$, $`L=29`$. Put $`a=(99+3u)/8`$, $`-1\le u\le1`$. Use the 104 roots of $`T_{104}`$, the Chebyshev polynomial, in $`u`$. We first prove a common analytic bound on the closed Bernstein ellipse of parameter 5. There $`y=\Re a>11`$ and $`|\Im a|<1`$.

The complex beta measure is dominated in modulus by $`(|a|/y)\,dP_y\le1.0042\,dP_y`$ by the [beta duplication argument](beta-continuum.md#a-uniform-analytic-bound-on-moments). Duplication of the digamma function gives
```math
 \log 2-\mu(a)=\frac12\int_0^\infty
 \frac{e^{-(a+1/2)r}}{1+e^{-r/2}}\,dr,\quad
 |\mu'(a)|\le\frac1{4(y+1/4)^2}.
```
Indeed $`1+e^{-r/2}\ge2e^{-r/4}`$. Hence $`48|\mu(a)-\mu(y)|<0.095`$. For $`R=(2U-1)^2`$ use
```math
 0\le\log2-H\le R/2+0.194R^2,\qquad
 \mathbb E_y R^j=\prod_{k=1}^j\frac{2k-1}{2y+2k-1}
```
from the [entropy series](beta-shape.md#the-limit-as-the-split-concentrates). For $`W=48(\mu(a)-H)`$ this gives $`\mathbb E_y|W|^2\le48^2\mathbb E_{11}(R/2+0.194R^2)^2+0.095^2<4`$ by centering at $`\mu(y)`$.

Iterate $`\phi\mapsto\mathbb E_a[e^{itW}\phi(tU)\phi(tV)]`$ from 1. All iterates are analytic in the parameter by dominated integration on compact sets. For $`0\le t\le0.08`$ they satisfy $`|\phi(t)-1|\le6t^2`$. Indeed $`\mathbb E_a W=0`$ and the quadratic remainder plus the two child errors and their product cost at most
```math
 1.0042\,e^{0.095t}t^2\left(2+6\cdot12/23+36t^2/16\right)<6t^2
```
for positive $`t`$. On this range $`1+6t^2\le e^{F(t)}`$ for $`F(t)=0.34t\log(1+160t)`$, by concavity of the logarithm. We claim the same upper bound $`e^{F(t)}`$ for the modulus through $`L`$. Use
```math
 F(t)-F(tU)-F(tV)\ge0.34t H-0.68/160,\qquad
 H\ge(1-R)\log2 .
```
The first follows by replacing $`\log(1+160s)`$ by $`\log(160s)`$ at cost at most $`1/160`$ after multiplication by $`s`$. In the second use the positive entropy series. Also $`\mathbb E_y e^{wR}\le(1-w/11)^{-1/2}`$ for $`0\le w<11`$ by the moments. With $`w=0.34t\log2`$ the logarithm of the ratio of the next bound to $`e^{F(t)}`$ is at most
```math
 \log(1.0042)+0.095t+0.68/160-w-\tfrac12\log(1-w/11).
```
This convex function is negative at both endpoints $`0.08,29`$. The induction follows. Since $`F(29)<84`$, normal families and convergence of the real finite-tree transforms give an analytic extension bounded by $`e^{84}`$ on this ellipse. The estimates hold on an open neighborhood by the strict geometric margins.

The [cosine aliasing argument](beta-continuum.md#from-samples-to-a-whole-interval) gives interpolation error at most $`5e^{84}5^{-104}<10^{-34}`$. For the derivative in $`a`$ the error is below $`10^{-29}`$, since $`\|T_j'\|_\infty\le j^2`$ and
```math
 \frac83\,4e^{84}\sum_{j\ge104}j^2 5^{-j}<10^{-29}.
```
Both inequalities hold uniformly in frequency. The interpolation norm is below 6 for both grids used here, of sizes 82 and 104. The reflected Dirichlet kernel bound in [Paper 4, Section 6](../papers/shape/orders.tex) is $`2.4+(2/\pi)\sum_{j=1}^{103}1/j<6`$.


## 3. Certifying one frequency calculation

Fix one real parameter node. Set $`h=1/10`$, $`d=48h`$, $`B_a=B(a,a)`$ and
```math
 G(z)=z^{a-1}e^{idz(\log z-3)}\phi_a(hz),\qquad
 B_a z^a e^{-id\mu z}G(z)=\int_0^z G(v)G(z-v)\,dv .
```
This is the fixed-point identity after the substitution $`v=zU`$. The linear term in the phase centers the oscillation. Write $`m_j=\mathbb E Z_a^j`$. The [beta moment recurrence](beta-matrix.md) computes the moments through order 160 with the change of scale $`(12/a)^j`$. For real arguments we repeatedly use
```math
 \left|\phi_a(t)-\sum_{j<p}\frac{(it)^j m_j}{j!}\right|
 \le |t|^p m_p/p!\qquad(p\ \text{even}).
```

**Interpolation on frequency cells.** Keep $`G`$ exact on $`[0,1]`$. On $`[n,n+1]`$, $`1\le n<290`$, use a polynomial $`P_n(z-n)`$ of degree below $`N=82`$ proposed at the mapped roots of $`T_N`$. Put $`w=n+1/2`$, and take $`r=1.35,2.28,3`$ for $`n=1,2,\ge3`$ respectively. Set
```math
 \rho=2r+\sqrt{4r^2-1},\qquad
 A=\max\{|\log(w-r)-3|,|\log(w+r)-2|\}.
```
An upper bound for the interpolation error at exact nodal values is
```math
 e_n=\frac{2r}{r-1/2}\frac{10(w+r)^{a-1} e^{dr A}}{\rho^N-\rho^{-N}}
     +7(n+1)^{a-1}\frac{(h/2)^{80}m_{80}}{80!}.
```
To see this, temporarily replace $`\phi_a(hz)`$ by its Taylor polynomial of degree 79 at $`w`$ in the variable $`z`$. Its modulus on the radius-$`r`$ circle is below 10, since the code verifies $`\sum_{j<80}\sqrt{m_{2j}}(3h)^j/j!<10`$. The phase bound follows from $`0\le \Re z\,\arg z/\Im z\le1`$ off the real axis in the right half-plane. The Cauchy interpolation formula gives the first term, using $`|T_N(2(z-w))|\ge(\rho^N-\rho^{-N})/2`$ on the circle. On the real cell the Taylor replacement costs the second term by the real remainder and the interpolation norm.

**Residual.** Write $`P`$ for the piecewise approximation. For the first three positive cells bound the maximum nodal discrepancy $`\epsilon_n`$ directly by the order-160 remainder and ball evaluation. For later cells take the maximum absolute nodal residual of the convolution equation with $`P`$ substituted for $`G`$, divided by $`B_a n^a`$. The iterative matrix solve only proposes a polynomial. The verifier evaluates the residual with the proposed coefficients held fixed.

For the polynomial terms, paired cells with indices summing to $`n`$ use
```math
 \int_0^x v^i(x-v)^j\,dv=x^{i+j+1}i!j!/(i+j+1)! .
```
Those summing to $`n-1`$ use reflected polynomials at $`1-x`$. Terms involving cell zero are integrated against powers of $`x-v`$ on $`[0,x]`$ and $`1+x-v`$ on $`[x,1]`$. For these use the Taylor polynomial through degree 159 for $`\phi_a(hv)`$ and the phase terms through degree 171 in $`idv(\log v-3)`$. Each remainder is below $`10^{-100}`$ by the moment bound and $`(3d)^{172}/172!`$. Include the phase error in each power integral before multiplying by the characteristic function coefficients, then add the latter approximation error using the exact phase of modulus one. The integral recurrence for $`\lambda>0`$ is
```math
 \int_0^x v^{\lambda-1}\frac{(\log v-3)^j}{j!}\,dv
 =\frac{x^\lambda}{\lambda}S_j,\quad S_0=1,\quad
 S_j=\frac{(\log x-3)^j}{j!}-S_{j-1}/\lambda .
```

Let $`b_0=1`$ and bound $`\|P_j\|_\infty`$ by $`b_j`$ using sums of absolute coefficients on four equal subintervals rescaled to $`[-1,1]`$. Take $`E_0=0`$ and initially $`E_n=e_n+6\epsilon_n`$ for $`1\le n\le3`$. For $`n\ge4`$ use
```math
 E_n=\frac{e_n+6\epsilon_n+
 \dfrac{6}{B_a n^a}\sum_{j=0}^{n-1}(2b_j+E_j)
 \max(E_{n-1-j},\mathbf1_{\{j>0\}}E_{n-j})}
 {1-12/(a B_a n^a)} .
```
These bound $`\|G-P_n\|`$ on each cell in local coordinates. Indeed $`G*G-P*P=(G+P)*(G-P)`$. On cell $`j`$ of the first factor the two indicated indices cover the second factor, with the unknown current error handled separately. Its multiplier before interpolation is at most $`2/(a B_a n^a)`$ since $`|G(v)|\le v^{a-1}`$ on the first cell. The final partial cell of the first factor has zero second-factor error. The verifier checks positivity of the denominator.

**Inversion.** Undo the phase and power, with error $`E_n/n^{a-1}`$ for $`n>0`$. The code bounds $`|\phi_a(t)|`$ on each frequency cell by the smaller of 1 and $`(b_n+E_n)/n^{a-1}`$, using 1 on the initial cell. It also encloses
```math
 G_k(a)=\Re\int_0^L(-it)^k e^{-itx_0}\phi_a(t)\,dt,\qquad 0\le k\le8.
```
Use 32-point Gauss–Legendre quadrature per cell. In the expectation expand $`e^{it(Z_a-x_0)}`$ about the cell midpoint through degree 53. After multiplication by $`t^k`$ the degree is at most 61, hence integrated exactly. Positivity of the weights bounds the total quadrature error by
```math
 2L^{k+1}(h/2)^{54}\,2^{53}(m_{54}+x_0^{54})/54!.
```
The code separately adds the integrated error from the frequency approximations.


## 4. Uniform tail and parameter differences

Set $`b=2.04`$, $`B=240`$, $`H_1=8\,000\,000`$, $`q=0.015`$ and $`p=0.002`$. The sample bounds are
```math
 e^{bt}|\phi_a(t)|<36\quad(0\le t\le L),\qquad
 |\phi_a(t)|<0.0022\quad(4.3\le t\le L).
```
Section 2 and the interpolation norm imply, for all parameters on the interval,
```math
 |\phi_a(t)|\le B e^{-bt},\qquad
 |\partial_a\phi_a(t)|\le H_1 e^{-bt}\quad(0\le t\le L),\qquad
 |\phi_a(t)|<q\quad(t\ge4.3).
```
For the derivative use Markov's polynomial inequality on the interpolant with factor $`(8/3)103^2`$, valid for complex polynomials by taking a rotated real part. The analytic interpolation errors are included. For the last bound, a first contact beyond $`L`$ is impossible since the larger child frequency lies between $`t/2`$ and $`t`$ almost surely, and the smaller factor has modulus at most one.

Let $`m=\min(U,V)`$, $`M=1-m`$. Throughout the parameter interval
```math
 \Pr(m<0.15)\le\frac{2(0.15)^{12}}{12 B(13,13)}<p,\qquad
 \mathbb E m^{-3}\le 2\mathbb E U^{-3}<22 .
```
The first uses monotonicity of the unnormalized integrand and the beta integral. For the second use $`\prod_{j=1}^3(2a-j)/(a-j)`$, decreasing in $`a`$. Put
```math
 A_k=\frac{e^{-bL}L^k}{b-k/L},\qquad
 T_k=\frac{B^2 A_k}{1-2^{k+1}(q+p)},\qquad 0\le k\le4.
```
Then $`\int_L^\infty t^k|\phi_a(t)|\,dt\le T_k`$. Integrate the split equation in modulus first up to any finite cutoff. When $`Mt\le L`$ the bound follows from $`\int_L^\infty t^k e^{-bt}\,dt\le A_k`$ by $`\log(t/L)\le(t-L)/L`$. When $`Mt>L`$, change variable to $`Mt`$ and bound the smaller child by $`q`$ unless $`m<0.15`$, since $`0.15L>4.3`$. This costs at most $`2^{k+1}(q+p)`$ times the original truncated integral, which can be absorbed.

For distinct parameters $`a,a'`$ let $`\Delta(t)=|\phi_a(t)-\phi_{a'}(t)|/|a-a'|`$. For $`0\le k\le2`$ we claim
```math
 \int_L^\infty t^k\Delta(t)\,dt\le S_k
 =\frac{(10B^2+2BH_1)A_k+B^2A_{k+1}
       +2^{k+1}(10+H_1)T_k+2^{k+2}T_{k+1}}
 {1-2^{k+1}(p+q)-22q}.
```
To verify this, first vary the split measure and phase while holding the two child functions fixed. At each intervening parameter the beta score is $`\log(UV)-\mathbb E\log(UV)`$ and its mean absolute value is below 10, by $`- \log u\le1/u`$ and the beta inverse moment. The phase derivative costs at most $`t`$. Next vary the two child functions one at a time under a fixed split measure.

* If $`Mt\le L`$, all terms together cost at most $`((10+t)B^2+2BH_1)e^{-bt}`$ after integrating over the split.
* If $`Mt>L`$, the measure and phase terms cost $`2^{k+1}10T_k+2^{k+2}T_{k+1}`$ after changing variable to $`Mt`$. The larger-child difference costs at most $`2^{k+1}(p+q)`$ times the integral of $`t^k\Delta(t)`$, as before.
* For the smaller-child difference with $`Mt>L`$ and $`mt\le L`$, use $`\Delta(mt)\le H_1`$ and the larger factor to obtain $`2^{k+1}H_1 T_k`$. For $`mt>L`$ the larger factor is below $`q`$. Changing variable to $`mt`$ costs at most $`22q`$ times the difference integral.

The same finite-cutoff argument proves the claim. Thus all tails of the inversion integrals through order two are Lipschitz in the parameter with constants $`S_k`$, uniformly in the spatial argument. Their derivatives exist almost everywhere for each fixed spatial argument. This avoids differentiating an uncontrolled asymptotic expansion.

## 5. Final interval tests and reproduction

The program interpolates $`G_0,\ldots,G_8`$ from Section 3 in the parameter. By integrating the bounds of Section 2, the errors for $`G_k`$ and its parameter derivative are bounded by $`L^{k+1}`$ times $`10^{-34}`$ and $`10^{-29}`$ respectively. Taking real parts commutes with interpolation on the real axis. Keep the midpoints of the first 26 Chebyshev coefficients. Charge their radii and the moduli of all remaining coefficients to the error, with the extra factor $`8j^2/3`$ at degree $`j`$ for the parameter derivative.

For $`x=x_0+y`$ use $`\sum_{k=j}^8 G_k(a)y^{k-j}/(k-j)!`$ to enclose $`g^{(j)}`$ for $`0\le j\le4`$. Add the error
```math
 T_j+\frac{B\,9!}{b^{10}}\frac{|y|^{9-j}}{(9-j)!}
```
by the ninth derivative bound for the truncated integral. For the parameter derivative through order two use the differentiated interpolants and replace $`T_j,B`$ by $`S_j,H_1`$. Fourier inversion gives the claimed enclosures, including the factor $`\pi`$ in $`g`$. Apply the product rule, in particular
```math
 D_x=g g'''-g'g'',\quad D_{xx}=g g^{(4)}-(g'')^2,\quad
 D_a=g_a g''+g\partial_a g''-2g'\partial_a g'.
```
The verifier recursively bisects the rectangle for the first two sign bounds and uses 7,500 equal parameter intervals for the test at the fixed position. Every assertion is an interval comparison. The printed decimal values are diagnostics.

From the repository root with assertions enabled, Linux or another system supporting `fork`, Python and `python-flint==0.9.0`, run
```sh
python3 scripts/check_beta_transition.py --jobs 26
python3 scripts/check_beta_continuum.py --jobs 20
python3 scripts/check_beta_range.py
```
The worker count can be reduced. The first command generates all 104 samples in memory. The others certify the remaining half-line. See the recorded outputs for the [crossing](../results/beta-transition.txt), [polynomial tests](../results/beta-continuum.txt) and [large parameters](../results/beta-range.txt).
