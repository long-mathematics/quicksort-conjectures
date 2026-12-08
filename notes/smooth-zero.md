# Smooth parameter dependence at zero and an obstruction to accumulating transitions

**Research note · 8 December 2026.** Proposed proof awaiting independent review. Let $`Y_a=\mu_a X_a`$ for $`a>0`$, and let $`Y_0`$ be the [endpoint law](beta-zero.md). Write $`f_a`$ for its density and $`K(a,x)=(\log f_a)''(x)`$ for spatial log curvature. All parameter derivatives at zero below are **right derivatives**. We prove smoothness up to zero. We do not prove quasianalyticity there.

**Theorem 1.** The map $`(a,x)\mapsto f_a(x)`$ is smooth up to $`a=0`$. Near zero each spatial derivative, including order zero, has a holomorphic extension in $`x`$ to a common strip on which it and all its parameter derivatives are continuous and bounded on smaller strips.

**Theorem 2.** Suppose both log-concave parameters and parameters failing log-concavity occur arbitrarily close to zero on the positive side. Then the endpoint is log-concave, with at least one and only finitely many points of zero log curvature. Take $`R`$ so large that both tails outside $`[-R,R]`$ have strictly negative log curvature uniformly for $`0\le a\le1`$. Such an $`R`$ exists by the [left](beta-left-zero.md) and [right](beta-right-curvature.md) tail theorems. The **signed compact maximum**
```math
 J(a)=\max_{|x|\le R} K(a,x)
```
satisfies $`|J(a)|=O_N(a^N)`$ for every positive integer $`N`$. We do not assume that the maximum is smooth. In addition, at some endpoint contact there is a smooth function of the nearby complex curvature zeros which is flat at zero, meaning every derivative there including order zero vanishes, yet takes both zero and strictly positive values arbitrarily close to zero. Its precise definition is given below. For a contact with $`K_{xx}(0,x_0)<0`$ the local maximum itself is smooth and can be used if its sign status changes arbitrarily close to zero.

Combined with [finiteness away from zero](parameter-count.md), this gives necessary infinite-order degeneracy for infinitely many log-concavity transitions. It does not rule out that degeneracy.

## Uniform inversion of the linearized split equation

Write $`v=1-u`$, $`H=-u\log u-v\log v`$, $`P_a=\operatorname{Beta}(a,a)`$ and $`\phi_a(t)=\mathbb E e^{itY_a}`$. We use the uniform exponential moments and tilted Fourier estimates in [the endpoint proof](beta-zero.md). In particular for some $`C,c>0`$
```math
 |\phi_a(t)|\le C e^{-c|\Re t|}
 \qquad(0\le a\le1,\ |\Im t|\le1).
 \tag{1}
```
These are entire functions of $`t`$, with value one and derivative zero at the origin. For $`0<R,d`$ small use the Banach space $`E_{R,d}`$ of holomorphic functions on $`|\Im t|<R`$ with finite norm
```math
 \|h\|_{R,d}=\sup_{t\ne0,\ |\Im t|<R}
 \frac{e^{d|\Re t|}|h(t)|}{|t|^2}.
```
In particular the functions vanish to order at least two at zero. Completeness follows by taking locally uniform limits. All $`\phi_a`$ belong to the affine space $`\phi_0+E_{R,d}`$ with uniformly bounded differences from $`\phi_0`$ by (1) and the moment bounds.

For $`0<a\le1`$ and $`0\le b\le1`$ put
```math
 \mathcal L_{a,b}h(t)=\int e^{it(\mu_a-H)}
 \big[h(tu)\phi_b(tv)+\phi_b(tu)h(tv)\big]\,dP_a(u).
```
There exist $`R_0,d_0,\eta>0`$ such that for $`0<R\le R_0`$ and $`0<d\le d_0`$
```math
 \|\mathcal L_{a,b}\|_{E_{R,d}\to E_{R,d}}\le1-\eta a .
 \tag{2}
```
Importantly the child parameter $`b`$ need not equal the split parameter $`a`$.

To prove this, write $`r=|\Re t|`$. After taking out the norm of $`h`$, the first summand in the norm estimate costs at most
```math
 \int e^{R(\mu_a+H)} u^2 e^{drv}|\phi_b(tv)|\,dP_a(u).
```
Choose a fixed $`L`$ so large that for $`rv>L`$ the last two factors $`e^{drv}|\phi_b(tv)|`$ have product at most one whenever $`d\le c/2`$. For $`rv\le L`$ this product is at most
$`1+C_1(drv+R^2v^2)`$, since $`|\phi_b(tv)|\le\mathbb E e^{-v\,\Im(t)Y_b}\le1+C_2R^2v^2`$ by centering. The phase factor contributes an integrated excess $`O(Ra)`$ by boundedness of $`H`$ and $`\mu_a=O(a)`$. The other excesses use
```math
 \int u^2v^2\,dP_a=O(a),\qquad
 r\int_{rv\le L} u^2 v\,dP_a
 \le C_3 a r\int_0^{\min(1,L/r)}dv\le C_3 a L ,
```
with the zero-frequency case immediate. Here $`dP_a\le C_3 a\,du/(uv)`$. Include the symmetric term. The leading integral is $`\mathbb E(U^2+V^2)=1-a/(1+2a)`$, so the total excess $`O(a(R+R^2+d))`$ can be absorbed by choosing $`R_0,d_0`$ small. This proves (2).

## Smoothness of the compensated equation

For a centered input $`\psi\in\phi_0+E_{R,d}`$ define
```math
 \begin{aligned}
 \mathcal F(a,\psi)(t)
 &=\frac{e^{it\mu_a}-1}{a}\,\psi(t)\\
 &\quad+e^{it\mu_a}\int
 [e^{-itH}\psi(tu)\psi(tv)-\psi(t)]\,d\nu_a(u),
 \qquad \nu_a=P_a/a .
 \end{aligned}
 \tag{3}
```
At $`a=0`$ take the continuous extensions $`\mu_0=0`$, $`(e^{it\mu_a}-1)/a\to it\zeta(2)`$ and $`\nu_0(du)=du/(2uv)`$. The fixed-point and endpoint equations give $`\mathcal F(a,\phi_a)=0`$. For $`a>0`$ this is the split equation minus its input divided by $`a`$.

For any $`0<R'<R\le R_0`$ and $`0<d'<d\le d_0`$, (3) is a smooth map of the real parameter and the affine input into $`E_{R',d'}`$, with every fixed order of derivative bounded on bounded input sets, uniformly on $`0\le a\le1`$. We give the details because the factor $`1/a`$ would otherwise cause a problem at zero.

The factor $`1/(a\mathrm B(a,a))=\Gamma(1+2a)/(2\Gamma(1+a)^2)`$ extends analytically to a neighborhood of $`[0,1]`$. Hence for each integer $`j\ge0`$,
```math
 |\partial_a^j(d\nu_a/du)|\le C_j (uv)^{-1}(1+|\log(uv)|^j).
```
Also $`\mu_a=a\int H\,d\nu_a`$ is smooth, and the quotient in (3) uses the removable formula
$`it(\mu_a/a)\int_0^1 e^{it\theta\mu_a}\,d\theta`$. All parameter derivatives of the phase factors and quotient cost at most fixed polynomials in $`|t|`$ on the strip, since the parameters here are real.

For $`u\le1/2`$ split the bracket as
```math
 (e^{-itH}-1)\psi(tu)\psi(tv)
 +(\psi(tu)-1)\psi(tv)+\psi(tv)-\psi(t).
```
On the smaller strip, $`\psi`$ and its first derivative are bounded by a fixed polynomial in $`|t|`$ times $`e^{-d|\Re t|}`$ by the norm and Cauchy's estimate. For the last difference integrate the derivative on the segment from $`tv`$ to $`t`$. For the middle difference use $`|\psi(tu)-1|\le C|t|u`$ and retain the decay at $`tv`$. To avoid losing exponential decay when $`u`$ is not small relative to $`1/|t|`$, use this decomposition only for $`u|t|\le1`$. Then $`e^{-d v|\Re t|}\le e^d e^{-d|\Re t|}`$. For $`u|t|>1`$ use the original bracket, with full decay from the product, and insert the factor $`u|t|\ge1`$. Thus the full bracket is bounded by
```math
 C(1+|t|)^m e^{-d|\Re t|}(H+u)
```
for some fixed $`m`$, on bounded input sets. The same conclusion holds on the other half by symmetry. All the parameter derivatives of the measure are integrable against this endpoint compensation. The polynomial growth is absorbed on reducing $`d`$ to $`d'`$. Derivatives in the input obey the same estimates by extracting the coefficients of the polynomial of degree two in input perturbations. Finally the value and first frequency derivative of (3) vanish at zero, since $`\psi(0)=1`$, $`\psi'(0)=0`$ and $`\int H\,d\nu_a=\mu_a/a`$. This cancellation holds also for all its derivatives in the input and parameter. Cauchy's estimate on a small disk about zero supplies the required quadratic bound. These estimates justify differentiation in norm, for example by bounding the next derivative for the parameter remainder and using the exact quadratic expansion for input increments.

## Passing derivatives to zero

In the following argument a statement on all smaller spaces means any $`E_{R,d}`$ with $`0<R<R_0`$, $`0<d<d_0`$. Whenever (3) is differentiated one may first work in a strictly larger strip with strictly larger decay exponent and take the result on the desired smaller space. Only finitely many intermediate spaces are needed at any fixed derivative order.

First the map $`a\mapsto\phi_a-\phi_0`$ is Lipschitz on all smaller spaces. Indeed for $`a>0`$ and $`b\ge0`$ in the parameter interval the identity for the difference of two products gives
```math
 \frac{I-(\mathcal L_{a,a}+\mathcal L_{a,b})/2}{a}
   (\phi_b-\phi_a)=\mathcal F(b,\phi_b)-\mathcal F(a,\phi_b).
```
The inverse of the operator on the left has norm at most $`1/\eta`$ by (2) and a geometric series. The right side is $`O(|a-b|)`$ by the smoothness estimates.

Write $`A_a=-D_\psi\mathcal F(a,\phi_a)=(I-\mathcal L_{a,a})/a`$ for $`a>0`$. This operator too has inverse norm at most $`1/\eta`$ on each smaller space. Taylor expansion of $`\mathcal F(b,\phi_b)=0`$ about $`(a,\phi_a)`$ with the Lipschitz bound gives, for fixed $`a>0`$,
```math
 A_a(\phi_b-\phi_a)=(b-a)\partial_a\mathcal F(a,\phi_a)+O(|b-a|^2).
```
Thus $`h_1=\partial_a\phi_a=A_a^{-1}\partial_a\mathcal F(a,\phi_a)`$ exists and is uniformly bounded on every smaller space, including as $`a\downarrow0`$.

For clarity, if $`A_a h(a)=G(a)`$ with $`h`$ uniformly bounded on every smaller space and $`A,G`$ continuous with the indicated loss of strip and exponent, then $`h`$ is continuous for positive parameters by
```math
 A_a(h(b)-h(a))=G(b)-G(a)-(A_b-A_a)h(b).
```
If $`A,G`$ are continuously differentiable with that loss, divide by $`b-a`$ and take the limit to get $`h'=A_a^{-1}(G'-A_a'h)`$. Apply this first to $`h_1`$ and then successively to the differentiated fixed-point equation. At order $`j`$ its only term involving $`h_j=\partial_a^j\phi_a`$ is $`-A_a h_j`$. The other terms involve bounded derivatives of (3) and lower derivatives of $`\phi_a`$. Induction gives existence, continuity and uniform bounds for all $`h_j`$ on every smaller space for positive parameters. The inverses on nested spaces agree by uniqueness.

The bound on $`h_{j+1}`$ makes $`h_j`$ uniformly Lipschitz down to zero in each such norm. The limits are successive right derivatives by integrating on $`[\epsilon,a]`$ and letting $`\epsilon\downarrow0`$. Fourier inversion and its differentiated versions now hold on a common complex spatial strip, since the bounds for every derivative have the same fixed exponential decay exponent if we choose one smaller space. This proves Theorem 1.

## What must be flat if the sign status keeps changing?

If log-concave parameters approach zero then $`f_0`$ is log-concave by [density convergence](beta-zero.md). If failures approach zero as well, compactness of the common tail window forces at least one zero of $`K(0,\cdot)`$ there. The zeros are finite by analyticity since an affine log density on the whole line is impossible. Each zero has finite even order with negative leading coefficient. By [the endpoint score restriction](gaussian-endpoint.md) each has $`-(\log f_0)'<2`$.

Fix one such contact $`x_0`$ of order $`m`$. In a small closed complex disk about $`z=0`$ the function $`K(a,x_0+z)`$ is holomorphic in $`z`$ and smooth in $`a`$ up to zero by Theorem 1 and positivity at the center. Choose the disk to have no other zero at $`a=0`$ and no boundary zero. For small $`a`$ there are exactly $`m`$ complex zeros in the disk counted with multiplicities, all converging to zero. Let $`P_a(z)`$ be the monic polynomial of these zeros. Its coefficients are real and smooth up to zero, since for every $`k\ge0`$ their power sums are given by
```math
 s_k(a)=\frac1{2\pi i}\oint z^k
 \frac{\partial_z K(a,x_0+z)}{K(a,x_0+z)}\,dz
```
on the boundary, and Newton's identities recover the coefficients. On the real diameter the factorization
```math
 K(a,x_0+z)=-U_a(z)P_a(z)
```
has $`0<c\le U_a(z)\le C`$ uniformly. Indeed the quotient and its reciprocal have removable singularities and are bounded on the boundary by continuity. Apply the maximum modulus principle to both. The sign follows at a real boundary point and then on the whole diameter. Use disjoint disks at the finitely many contacts. Outside their real diameters and within the fixed window the curvature stays uniformly negative for all small parameters.

For a disk define the real $`m\times m`$ matrix $`D_a=(s_{i+j}(a))_{0\le i,j<m}`$. Its rank equals the number of distinct **complex** roots of $`P_a`$. Indeed over the complex numbers it factors as the Vandermonde matrix of the distinct roots times the diagonal matrix of their positive multiplicities times the transposed Vandermonde matrix. The first matrix has full column rank and its transpose full row rank. Write
```math
 r=\limsup_{a\downarrow0}\operatorname{rank}D_a,\qquad
 \mathcal D(a)=\sum_{|I|=|J|=r}(\det D_a[I,J])^2 .
```
The rank is at most $`r`$ for all sufficiently small positive parameters and equals $`r`$ arbitrarily close to zero. If it is constant there, every local root has constant multiplicity and remains real or remains nonreal, locally in the parameter. To see this, separate the distinct roots by disjoint small disks and count roots in each with multiplicity. Each disk must contain a single distinct root since the total number stays fixed. Conjugation keeps a real root real. Therefore whether $`P_a`$ takes a negative real value is locally constant, hence constant on that parameter interval. In fact a monic even-degree real polynomial takes a negative value exactly when it has a real root of odd multiplicity, and all roots here are inside the chosen contact disk.

If every contact disk had eventually constant rank, the global sign status could not change arbitrarily near zero. Thus for at least one disk $`\mathcal D(a)`$ takes both zero and positive values arbitrarily close to zero. It is smooth, so Taylor's theorem forces all its derivatives at zero to vanish. This proves the claimed nontrivial flatness obstruction. Taking the full discriminant alone could miss this conclusion because an unrelated repeated root may persist.

## Size of the signed maximum

For each disk take the maximum of $`-P_a(z)`$ on its real diameter, and let $`B(a)`$ be the largest of these finitely many maxima. For small $`a`$ the signs of $`B(a)`$ and $`J(a)`$ agree and $`|J(a)|\le C' |B(a)|`$ by the two-sided bounds on $`U_a`$ and strict negativity on the rest of the window. Here both maxima tend to zero. The assertion for a nonpositive maximum follows by evaluating at an optimizer for $`B`$.

Fix $`N\ge1`$ and replace all coefficients of the polynomials by their Taylor polynomials through order $`N-1`$ at zero. The resulting maximum $`B_N(a)`$ differs from $`B(a)`$ by at most $`C_N a^N`$ on a fixed small parameter interval, by uniform approximation on the finitely many diameters. It is semialgebraic by real quantifier elimination, or simply definable in the o-minimal structure used in [the positive parameter argument](parameter-count.md) since only polynomials and compact intervals occur. The set where $`B_N(a)\le C_N a^N`$ contains a sequence approaching zero of log-concave parameters. The set where $`B_N(a)\ge-C_N a^N`$ contains a sequence of failures approaching zero. Each set is a finite union of intervals and points, so both contain a whole interval immediately to the right of zero. This proves $`|J(a)|=O_N(a^N)`$ as asserted.

One elementary first-order check is
```math
 \lim_{a\downarrow0}\frac{J(a)}a
 =\max_{x_i:\ K(0,x_i)=0}\partial_a K(0,x_i)
```
whenever the endpoint is log-concave with contacts. Evaluate at each contact for the lower bound. For the upper bound take maximizers approaching a limiting contact and use $`K(0,x)\le0`$ together with uniform first-order expansion. A nonzero value therefore gives constant sign status near zero. At a contact of order two the equation $`K_x=0`$ has a unique nearby smooth critical point by the implicit function theorem, a local maximum. Its value is smooth up to zero and is flat if it takes positive and nonpositive values arbitrarily close to zero, by Taylor's theorem.

These restrictions allow the possibility of infinitely flat behavior at the endpoint. They give no proof that an additional component of the failure set exists or that it is impossible.

## What the ranks would see near zero

Under the hypothesis of Theorem 2, the [finite-tree bounds](entropy-ranks.md) $`b_n`$ and the [deletion bounds](rank-deletion.md) $`c_N`$ would both converge to zero more slowly than every inverse power. Precisely, for every $`\epsilon>0`$,
```math
 n^\epsilon b_n\longrightarrow\infty,\qquad N^\epsilon c_N\longrightarrow\infty .
```
Only log-concavity at zero and the estimates $`[J(a)]_+=O_k(a^k)`$ for every $`k`$ are needed for these two displayed lower bounds. The assumption on nearby failures ensures that the bounds converge to zero.

Indeed, suppose that some nonpositive gap occurs along a sequence $`0<a_n\le n^{-\epsilon}`$ in either experiment, using $`N=n+1`$ for deletion and $`a_n`$ on the prescribed grid for finite trees. Use the reflected coordinate $`X=-Y_a`$. The estimates for [positivity below the detection threshold](transition-branches.md#positivity-below-the-threshold) still exclude extreme ranks. The tail bounds hold through zero, and for the finite-tree test $`a_n\ge1/n`$ keeps the [coupling error](entropy-ranks.md#why-finite-trees-suffice) exponentially small. The interior averaging formula and concentration there use only uniform density estimates and positivity on compact sets, available through zero. Thus a subsequence of rank fractions must converge to some $`u\in(0,1)`$ corresponding to a reflected endpoint contact of multiplicity $`m`$.

Write $`x_n`$ for the quantile at the rank fraction and $`z_j(a_n)`$ for the $`m`$ complex zeros in that contact disk, in reflected spatial coordinates. Put
```math
 D_n=\prod_{j=1}^{m}\max(n^{-1/2},|x_n-z_j(a_n)|)\ge n^{-m/2}.
```
As in the [local averaging argument](transition-branches.md#positivity-below-the-threshold), take subsequential limits of each normalized affine factor. The nonvanishing factor converges locally by the contour formula for the quotient. The result is a nonzero polynomial $`P(y)`$ as the limit of $`K(a_n,-x_n-y/\sqrt n)/D_n`$. Its positive part vanishes everywhere since $`[J(a_n)]_+/D_n=O(n^{m/2-k\epsilon})`$ for arbitrarily large $`k`$. The assumed gap sign would give nonnegative expectation of $`P`$ under a nondegenerate normal law, impossible for a nonzero nonpositive polynomial. This argument uses no smooth choice of individual roots at zero.

Hence all gaps in the indicated range are eventually strictly positive. Applying this with $`\epsilon/2`$ yields the stated limits.
