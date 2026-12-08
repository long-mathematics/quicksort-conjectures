# A split-coordinate obstruction at a first curvature contact

**Research note · 8 December 2026.** Proposed proof awaiting independent review. An earlier loss of log-concavity on either side of parameter 1 would require a specific excess of the variation of a conditional score over the curvature within the conditional laws. We give local and integral inequalities for that excess. They use only the root split and its two children. We have not proved that the inequalities are impossible before the [known threshold](beta-transition.md).

## A contact to test

Suppose a parameter $`a>0`$ has a globally log-concave density $`f`$ for the centered entropy variable $`Y=\mu_a X_a`$, with at least one zero of its log curvature. Let $`x`$ be the **leftmost** such zero. The [left](beta-left-curvature.md) and [right](beta-right-curvature.md) tail signs ensure its existence. In particular this setup applies at any positive endpoint of the component of log-concavity containing 1, by [stability of strict curvature](beta-right-curvature.md). If log-concavity fails anywhere in $`(0,a_*)`$, one such endpoint lies in that same open interval. The leftmost spatial zero need not be the one at which failure develops.

Fold the symmetric beta split to $`0<u<c=1/2`$. Write
```math
 v=1-u,\qquad w=uv,\qquad d=v-u,\qquad
 H=-u\log u-v\log v,\qquad \mu=\mathbb E H(U)>0.
```
For the conditional density given the folded root split, put
```math
 g_u(y)=\frac1v\int_{\mathbb R}f(z)
 f\left(\frac{y-\mu+H-uz}{v}\right)\,dz.
```
Let $`p_0(u)=2w^{a-1}/\mathrm B(a,a)`$ be the prior density and $`p(u)=p_0(u)g_u(x)/f(x)`$ the posterior density. This normalization is exact by the split recursion. Denote their distribution functions by $`F_0,F`$. Define
```math
 \ell(u)=\log g_u(x),\quad S(u)=\partial_x\log g_u(x),\quad
 k(u)=-\partial_x^2\log g_u(x),\quad r(u)=(\log p)'(u).
```
Throughout this note primes on split functions denote **split derivatives**, with $`x`$ fixed.

**Theorem.** At the chosen contact, $`k`$ is bounded away from zero on the whole folded split interval. The posterior satisfies
```math
 \boxed{\quad
 \int_0^c \frac{F(1-F)}{p}\,\frac{(S')^2}{k}\,du>1.
 \quad} \tag{1}
```
A second necessary inequality uses only the prior weight and conditional derivatives,
```math
 \int_0^c\frac{F_0(1-F_0)}{p_0}
 \left[\frac{(S')^2}{k}+\frac{\ell''}2-\frac{(\ell')^2}4
             -\frac{(a-1)d}{2w}\ell'\right]_+\,du>1.
 \tag{2}
```
Here $`[z]_+=\max(z,0)`$. Both integrals are finite. Finally at some **interior split**,
```math
 \frac{(S')^2}{k}+\frac{r'}2-\frac{r^2}4
 >\frac1{4w^2}+\frac2w .
 \tag{3}
```
The difference of the two sides of (3) is asymptotic to $`-a^2/(4u^2)`$ at zero. Thus a singular beta density at the end of the split interval cannot by itself provide this witness.

## Conditional regularity and the split flux

For each $`0<u\le c`$, $`g_u`$ has strictly negative log curvature everywhere. In fact the scores of the densities of $`uY_1`$ and $`vY_2`$ are strictly decreasing, since the analytic concave log density cannot be affine on any nonempty interval. At a fixed value of their sum the covariance of the two scores is strictly negative, since they vary in opposite directions under the positive conditional density. This covariance is the log curvature of the convolution, by putting one derivative on each factor. The [density and derivative bounds](split-shape.md#analyticity-and-strict-positivity) give absolute integrability of these first moments and their product before dividing by the positive convolution.

At $`u=0`$ the limiting conditional density is $`f(y-\mu)`$. The leftmost choice gives $`k(0)=-(\log f)''(x-\mu)>0`$. Indeed, the conditional density formula shows smooth dependence on $`y,u,H`$ treating $`H`$ as an independent variable near the full closed interval. Differentiate under the integral using bounded density derivatives, $`v\ge1/2`$ and finite moments of the other child. Hence $`k`$ is continuous and has a positive minimum. At zero,
```math
 \ell',S'=O(1+|\log u|),\quad
 \ell''=O(1/u),\quad
 r=(a-1)/u+O(1+|\log u|),\quad
 r'=-(a-1)/u^2+O(1/u).
```
Here we used $`H'=\log(v/u)`$ and $`H''=-1/w`$. Near $`c`$ all functions are smooth, with $`S'(c)=\ell'(c)=0`$ by symmetry.

Write $`E`$ for posterior expectation and $`m=ES=(\log f)'(x)`$. The second spatial derivative of the split equation, using the contact, gives
```math
 E k=\operatorname{Var}(S)>0 .
 \tag{4}
```
Introduce the split flux
```math
 h(u)=\frac1{p(u)}\int_0^u (m-S(t))p(t)\,dt .
```
Equivalently $`h=-\partial_x F/p`$, the velocity of a posterior quantile as the parent value varies. In particular $`h'+r h=m-S`$. Since the numerator vanishes at both endpoints, $`h=O(u)`$ at zero and $`h=O(c-u)`$ at $`c`$, and $`h'`$ is bounded. Integration by parts gives
```math
 E S'h=E(h'+r h)^2=\operatorname{Var}(S)
 =E\left[(h')^2-r'h^2\right].
 \tag{5}
```
For the last identity expand the square and integrate the derivative of $`h^2`$ against $`p r`$. The boundary term $`p r h^2`$ is $`O(u^a)`$ at zero. In particular $`S'h>k`$ somewhere in the interior since $`S'h`$ tends to zero at both ends while $`k`$ stays positive, and their expectations coincide.

## A strict quadratic inequality

Set $`q=\sqrt p\,h`$ and
```math
 V=\frac{(S')^2}{k}+\frac{r'}2-\frac{r^2}4 .
```
Equations (4) and (5) give the exact identity
```math
 \int_0^c\left[Vq^2-(q')^2\right]du
 = E\,k\left(1-\frac{S'h}{k}\right)^2 >0.
 \tag{6}
```
Indeed $`\sqrt p(h'+r h)=q'+r q/2`$, and the cross term integrates to $`-\int r'q^2/2`$ with zero boundary terms. The square on the right is strictly positive near $`c`$. All these integrals converge since $`q=O(u^{(a+1)/2})`$, $`q'=O(u^{(a-1)/2})`$ at zero, and $`q=O(c-u)`$ at $`c`$.

To obtain (3), use $`\psi=\sqrt w\,d>0`$ in the interior. Direct differentiation gives $`-\psi''/\psi=1/(4w^2)+2/w`$. Integration by parts gives
```math
 \int_0^c\left[(q')^2+\frac{\psi''}{\psi}q^2\right]du
 =\int_0^c \psi^2\left((q/\psi)'\right)^2du\ge0 .
```
The boundary terms $`(\psi'/\psi)q^2`$ vanish at both ends. Now (6) forces (3), and the stated asymptotic follows from the bounds on $`r,r',S'`$.

## Two integral bounds

For $`\rho=p`$ or $`\rho=p_0`$ write $`R`$ for its distribution function, $`s=(\log\rho)'`$ and $`V_\rho=s'/2-s^2/4`$. Then
```math
 B_\rho=\int_0^c ((q')^2-V_\rho q^2)\,du
 =\int_0^c\frac{((\sqrt\rho\,q)')^2}{\rho}\,du>0 .
```
The identity follows by expanding the square as before. The function $`\sqrt\rho\,q`$ vanishes at both ends, and cannot vanish identically by (4)–(5). Cauchy–Schwarz on $`(0,u)`$ and on $`(u,c)`$ bounds $`B_\rho`$ from below by
```math
 \rho(u)q(u)^2\left(\frac1{R(u)}+\frac1{1-R(u)}\right).
```
Consequently (6) gives
```math
 B_\rho<\int_0^c(V-V_\rho)q^2\,du
 \le B_\rho \int_0^c\frac{R(1-R)}{\rho}[V-V_\rho]_+\,du .
```
With the posterior this proves (1). With the prior use $`r=(a-1)d/w+\ell'`$ to obtain (2). Both weights $`R(1-R)/\rho`$ are $`O(u)`$ at zero and $`O(c-u)`$ at the other end. These bounds and the derivative estimates prove finiteness, even for $`0<a<1`$.

The strict inequalities here are necessary at a leftmost contact. They would exclude an earlier failure if one could prove that at least one fails at every candidate contact below $`a_*`$. The split recursion alone in the forms used above has not supplied such a bound.

## A necessary witness at every failing parameter

If the density fails log-concavity at any fixed $`a>0`$, all three inequalities must hold somewhere after a positive Gaussian smoothing. Indeed take the largest contact variance $`s`$ in [Theorem 2 of the Gaussian criterion](gaussian-criterion.md#the-test). The smoothed density $`f_s=f*\varphi_s`$ is log-concave with a nonempty bounded closed set of curvature zeros. Take its leftmost zero. Replace $`f`$ in the posterior denominator by $`f_s`$ and $`g_u`$ by $`g_u*\varphi_s`$. The latter is the density of
```math
 \mu-H(u)+uA+vB+\sqrt{2suv}\,G,\qquad
 A,B\sim f_s,\quad G\sim N(0,1)
```
with independent inputs, since $`u^2+v^2+2uv=1`$. The conditional log curvature is strictly negative by the same covariance argument, applied first to the children and then to the Gaussian. Smoothness in $`u,H,y`$ treated as separate variables follows by retaining the fixed Gaussian variance $`s`$ on the original conditional sum, differentiating the Gaussian density and using finite moments of the original children. At zero the conditional density becomes $`f_s(y-\mu)`$. The rest of the proof is unchanged.
