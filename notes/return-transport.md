# A finite-tree test for the direction of a return

Let $`Y=Y_a=\mu_a X_a`$ be the centered entropy variable with symmetric beta parameter $`a>0`$, and put $`V=\mathbb E Y^2`$. Write $`S(a)`$ for the least Gaussian variance that makes its density log-concave. We use the [Gaussian characterization](gaussian-criterion.md) and the [variance formula](mass-response.md#the-variance-is-strictly-completely-monotone). A return from failure to log-concavity would force a specific correlation, computable from a differentiated beta tree, to exceed every fixed multiple of a posterior cumulant deficit. The formula applies even at a contact of order higher than two. We have not excluded that correlation for the whole parameter range.

## Differentiating the split on a common probability space

Write $`F_a,p_a`$ for the distribution function and density of $`\mathrm{Beta}(a,a)`$. At each node of an infinite binary tree take an independent uniform variable $`T`$ and use $`U=F_a^{-1}(T)`$, $`B=1-U`$. Put $`H(u)=-u\log u-(1-u)\log(1-u)`$, $`\mu=\mathbb E H(U)`$ and
```math
 b(u)=-\frac{\partial_a F_a(u)}{p_a(u)},\qquad q=\mathbb E(U^2+B^2)=\frac{a+1}{2a+1}.
```
The derivative of $`U`$ is $`b(U)`$ on this probability space. The bounds used below hold locally uniformly in $`a>0`$. On $`0<u\le1/2`$ the density is comparable to $`u^{a-1}`$ with uniform constants, and the modulus of its parameter derivative is bounded by $`C u^{a-1}(1+|\log u|)`$. Integrating up to $`u`$ gives $`|b(u)|\le C u(1+|\log u|)`$. Reflection gives the other endpoint. Both $`b`$ and $`bH'`$ are bounded, and their dependence on the parameter and quantile is continuous at every interior quantile. Thus $`U`$ and $`H(U)`$ are continuously differentiable in mean square on this coupling, by dominated convergence.

For a node $`v`$ let $`p_v`$ be its mass, the product of the assigned proportions along its path. The sum $`Y_n=\sum_{|v|<n}p_v(\mu-H(U_v))`$ is a centered martingale. The variances of its successive increments are $`q^j\mathrm{Var}(H(U))`$ at depth $`j`$, so it converges in mean square to the centered solution $`Y`$ of the split equation. Its parameter derivative $`W=\partial_aY`$ exists in mean square and satisfies
```math
 W=UW_1+BW_2+\mu'+b(U)\big(Y_1-Y_2-H'(U)\big).                    \tag{1}
```
Here the subscripted pairs come from the two independent subtrees. To prove differentiability, let $`T_aD=U D_1+B D_2`$ on centered square-integrable functionals of the tree. Its norm on this space is $`\sqrt q`$. The centered forcing on the right of (1) therefore gives a unique $`W`$ by summing iterates of $`T_a`$. The difference quotient of the original split equation with parameters $`a+h,a`$ satisfies the same equation with operator $`T_{a+h}`$ and forcing
```math
 \frac{\mu_{a+h}-\mu_a-H(U_{a+h})+H(U_a)}h
 +\frac{U_{a+h}-U_a}{h}(Y_1-Y_2).
```
This forcing converges in mean square to that in (1), using independence of the root and its children. Also $`(T_{a+h}-T_a)W\to0`$ in mean square. Subtract (1) and absorb the contraction, which is uniform on compact positive parameter intervals. The same subtraction at two parameters shows continuity of $`W`$ there. In particular $`\mathbb EW=0`$ and $`\mathbb E(YW)=V'/2`$.

Subtract the change due to a uniform rescaling of every outcome. For $`\alpha=V'/(2V)`$ set $`J=W-\alpha Y`$, so $`\mathbb E J=\mathbb E(YJ)=0`$. Then
```math
 J=U J_1+B J_2+G,\qquad
 G=A(U)+b(U)(Y_1-Y_2),\qquad
 A(u)=\mu'-b(u)H'(u)-\alpha(\mu-H(u)).
```
The inner product of $`G`$ with $`UJ_1+BJ_2`$ is zero by the two orthogonalities of $`J`$, conditioning first on $`U`$. This gives its exact squared norm
```math
 D=\mathbb E J^2
 =\frac{\mathbb E A(U)^2+2V\mathbb E b(U)^2}{1-q}.                 \tag{2}
```
All inputs on the right are one-dimensional beta quantities.

## Derivative of the smoothing variance at a contact

Let $`s>0`$, $`y\in\mathbb R`$, $`g_y(x)=\exp(-(y-x)^2/(2s))`$ and $`h(y)=(2\pi s)^{-1/2}\mathbb Eg_y(Y)`$. Write $`Q`$ for the joint law of $`(Y,W)`$ weighted by $`g_y(Y)/\mathbb E g_y(Y)`$. Denote by $`\theta=\mathbb E_QY`$ the posterior mean and by $`\kappa_j`$ its cumulants of order $`j`$ for $`Y`$. Let $`L=(\log h)''`$. If $`y`$ is a contact of even order $`k\ge2`$ at the last smoothing variance, then
```math
 L=\cdots=\partial_y^{k-1}L=0,\qquad \partial_y^kL < 0,
 \qquad \kappa_2=s,\quad \kappa_3=\cdots=\kappa_{k+1}=0,\quad
 \kappa_{k+2}=s^{k+2}\partial_y^k L < 0 .
```
These are the derivatives of the Gaussian transform, since
$`\log h(y)=-y^2/(2s)+\log\mathbb E\exp(yY/s-Y^2/(2s))-\log(2\pi s)/2`$.
Define the monic Hermite polynomials $`H_j(z;s)`$ by the generating function $`\exp(tz-st^2/2)=\sum_jH_j(z;s)t^j/j!`$. With $`\xi=Y-\theta`$ write
```math
 P_k=(y-\theta)H_k(\xi;s)-H_{k+1}(\xi;s).
```
On any differentiable branch of last contacts of constant order,
```math
 \boxed{\ \frac{d}{da}\log\frac{S(a)}{V(a)}
 =-2\frac{\mathbb E_Q[J P_k]}{\kappa_{k+2}}\ },\qquad s=S(a).     \tag{3}
```
In particular, at a quadratic contact $`P_2=(y-\theta)(\xi^2-s)-(\xi^3-3s\xi)`$. This variance decomposition separates the effect of a pure change of scale exactly. The branch derivative is determined by the part of the tree derivative orthogonal to both constants and $`Y`$.

To prove (3), first hold $`y,s`$ fixed and put $`u(y)=\mathbb E_Q W`$, $`r=(\log h)'=(\theta-y)/s`$. Mean-square differentiability in (1) gives the continuity equation $`\partial_a h=-(hu)'`$, using the bounded Gaussian derivatives. For $`0\le j\le k+1`$,
```math
 u^{(j)}(y)=s^{-j}\mathbb E_Q[W H_j(\xi;s)].
```
Indeed $`u(y+st)=\mathbb E_Q[W e^{t\xi}]/\mathbb E_Q e^{t\xi}`$. The reciprocal denominator agrees with $`e^{-st^2/2}`$ through order $`k+1`$ by the contact cumulant identities. All derivatives are justified by the Gaussian weight and $`\mathbb E W^2<\infty`$. Now $`\partial_a\log h=-u'-ru`$. All derivatives of $`r`$ of orders $`1,\ldots,k`$ vanish at the contact. Consequently
```math
 \partial_a\partial_y^{k-2}L
 =-u^{(k+1)}-r u^{(k)}
 =s^{-(k+1)}\mathbb E_Q[W P_k].
```
The posterior expectations of $`H_1`$ through $`H_{k+1}`$ vanish, while $`\mathbb E_QH_{k+2}=\kappa_{k+2}`$. The recursion $`\xi H_j=H_{j+1}+js H_{j-1}`$ now shows $`\mathbb E_Q P_k=0`$ and $`\mathbb E_Q[Y P_k]=-\kappa_{k+2}`$. Finally the heat equation gives $`\partial_s\partial_y^{k-2}L=\partial_y^kL/2`$ at the contact. Differentiate $`\partial_y^{k-2}L=0`$ along the branch. The position derivative term vanishes. Substituting $`W=J+\alpha Y`$ gives $`S'/S=2\alpha-2\mathbb E_Q[J P_k]/\kappa_{k+2}`$, proving (3).

## What an earlier return would require

Suppose an open failing component has a positive log-concave right endpoint $`d`$. The [return expansion](return-pointwise.md) gives $`S(a)\sim C(d-a)^{2\beta}`$ and $`S'(a)/S(a)\sim-2\beta/(d-a)`$ with $`\beta,C>0`$. All last contacts have differentiable branches of locally constant order sufficiently close to this endpoint on the failing side. Since $`V'/V`$ is bounded near $`d>0`$, (3) yields, simultaneously at all such contacts,
```math
 \frac{\mathbb E_Q[J P_k]}{\kappa_{k+2}}\sim\frac{\beta}{d-a}
 \qquad(a\uparrow d).                                               \tag{4}
```
Thus it would suffice, on every compact positive parameter band below the largest log-concave parameter, to bound this quotient above at *some* last contact whenever $`S>0`$. The [global critical proof](critical-saddle.md) gives an interval of strict log curvature immediately below $`a_*`$. Any earlier failing parameter would lie in a component with a return at some positive $`d<a_*`$. A bound of the proposed kind would exclude (4), also for nontransverse or multiple contacts. The sign and relative size of the numerator at these unknown contacts remain unresolved.

The [large-parameter contact](large-residual.md) illustrates the role of the normalization in (3). Its local smoothing variance $`\sigma`$ satisfies $`\sigma\sim c_*/(16a)`$ and $`\sigma'\sim-c_*/(16a^2)`$. In the same entropy units $`V'\sim-1/(2a^3)`$ and $`V\to0`$, the latter also following from $`U\to1/2`$, bounded entropy and $`q\to1/2`$ in the variance formula. Integrating $`V'`$ gives $`V\sim1/(4a^2)`$. Consequently $`\sigma/V\sim c_*a/4`$ and $`(\log(\sigma/V))'\sim1/a>0`$. The derivation of (3) applies to this differentiable local quadratic branch with $`S`$ replaced by $`\sigma`$. Its Hermite quotient is asymptotic to $`-1/(2a)`$, whereas every return below $`a_*`$ would require the positive divergence in (4).

Even a subpower upper bound would suffice. Write $`R_+`$ for the positive part of the quotient in (4). It would be enough for the minimum of $`R_+`$ over last contacts on each compact parameter band to be $`O_\epsilon(S^{-\epsilon})`$ as $`S\downarrow0`$ for every $`\epsilon>0`$. Indeed at a return all quotients are asymptotic to $`\beta C^{1/(2\beta)} S^{-1/(2\beta)}`$, with the same leading term by (3). Choosing $`\epsilon<1/(2\beta)`$ gives a contradiction.

## A finite-tree formula with an error bound

For each depth $`n`$ put $`J_n=\partial_a Y_n-\alpha Y_n`$ and let $`\mathcal F_n`$ contain the split quantiles at depths below $`n`$. Differentiating the exact tree remainder gives
```math
 Y-Y_n=\sum_{|v|=n}p_vY_v,\qquad
 J-J_n=\sum_{|v|=n}(p_v J_v+\dot p_vY_v),\qquad \dot p_v=\partial_a p_v .
```
Here the subtrees $`(Y_v,J_v)`$ are independent of $`\mathcal F_n`$. It follows that $`Y_n,J_n`$ are the conditional expectations of $`Y,J`$ given $`\mathcal F_n`$. By independence and $`\mathbb E(YJ)=0`$,
```math
 \mathbb E|Y-Y_n|^2=q^n V,\qquad
 \mathbb E|J-J_n|^2=q^n\left[D+
 V\left(n\frac{2\mathbb E b(U)^2}{q}
     +n(n-1)\left(\frac{q'}{2q}\right)^2\right)\right].            \tag{5}
```
To verify the second identity, mark a path of depth $`n`$ by giving each pair of tree and leaf $`v`$ weight $`p_v^2/q^n`$ relative to the tree law times counting measure on leaves. This is a probability law. The chosen edge proportions $`C_i`$ and their derivatives $`\dot C_i`$ are independent pairs along the marked path, each with law
```math
 \mathbb E_*F(C,\dot C)=q^{-1}\mathbb E[
 U^2 F(U,b(U))+B^2 F(B,-b(U))].
```
All sibling subtrees retain their original independent law. Since $`\dot p_v/p_v=\sum_i\dot C_i/C_i`$, its marked second moment is the sum of $`n`$ copies of $`2\mathbb E b^2/q`$ and $`n(n-1)`$ copies of $`(q'/(2q))^2`$. This proves (5).

There is a quantitative bound for any fixed twice differentiable test $`\Phi`$ with bounded first two derivatives and bounded values. Under the marked law the mean of a chosen edge is $`\rho=\mathbb E(U^3+B^3)/q<1`$. Write $`M=\|\mu-H\|_\infty`$, $`M_b=\|b\|_\infty`$ and $`M_A=\|A\|_\infty`$ on the split interval, and take
```math
 C_Y=\frac{M}{1-\rho}+\sqrt V,\qquad
 C_J=\frac{M_A+M_b(C_Y+\sqrt V)}{1-\rho}+\sqrt D .
```
Then $`\mathbb E_*|Y_n|\le C_Y`$ and $`\mathbb E_*|J_n|\le C_J`$ for all $`n`$. Indeed, in the root recursions the marked child has a path of length $`n-1`$, with coefficient of mean $`\rho`$. The sibling has ordinary first absolute moments at most $`\sqrt V,\sqrt D`$. In the recursion for $`J_n`$, the additional term in the two child values of $`Y_{n-1}`$ costs at most $`M_b(C_Y+\sqrt V)`$. Induction starting with zero gives the displayed bounds. In particular $`\mathbb E[|J_n|\sum_{|v|=n}p_v^2]\le q^n C_J`$.

The bound for the numerator is
```math
 \left|\mathbb E[J\Phi(Y)]-\mathbb E[J_n\Phi(Y_n)]\right|
 \le \|\Phi'\|_\infty\sqrt{Vq^n}\,\|J-J_n\|_2
       +\tfrac12\|\Phi''\|_\infty Vq^n C_J .                        \tag{6}
```
In the term with $`J-J_n`$, subtract $`\Phi(Y_n)`$ by conditional centering, then use Cauchy–Schwarz. In the term with $`J_n`$, expand $`\Phi`$ to first order about $`Y_n`$. The linear term has zero conditional mean and the conditional second moment of the displacement is $`V\sum p_v^2`$. This proves (6). The analogous bound for the ordinary expectation $`\mathbb E\Phi(Y)`$ is $`\|\Phi''\|_\infty Vq^n/2`$.

For fixed $`s,y,\theta`$ the function $`\Phi(x)=g_y(x)P_k(x-\theta)`$, with $`P_k`$ regarded as a polynomial in its indicated argument, meets these hypotheses. The normalizing factor $`\mathbb E g_y(Y)>0`$, mean, and cumulants use ordinary polynomial-Gaussian tests. Thus every input to (3) at specified contact coordinates can be approximated by finite beta-tree integrals, with absolute numerator error $`O((1+n)q^n)`$ by (5)–(6). A lower bound for the nonzero cumulant deficit would also be needed to turn these absolute errors into a uniform bound for the quotient in (4).
