# The pole at a vanishing score gap

In any fixed positive spatial scaling of the entropy variable $`Y_a=\mu_aX_a`$, let $`r_a=(\log f_a)'`$, $`L_a=r_a'`$ and $`V(a)`$ be the variance in those coordinates. Write $`D(a)=\max_{l\le h}(r_a(h)-r_a(l))`$. At a maximizing pair with $`D>0`$ put
```math
 A=\frac{-V'}2\big(r_a''(l)-r_a''(h)\big),\qquad
 e_a(x)=\partial_x\!\left(\frac{\partial_a f_a-V'f_a''/2}{f_a}\right)(x),
 \qquad N=e_a(l)-e_a(h)-A .
```
The [score-gap identity](return-chords.md#the-largest-increase-of-the-unsmoothed-score) gives $`A\ge0`$ and $`N/D=-D'/D`$ at differentiability points. We determine the order of this quotient near a positive parameter where the gap vanishes. We also compute the separate contributions of the root, its descendants and the variance at the [known critical crossing](critical-saddle.md).

## A return forces a pole with residue greater than one

Suppose $`b>0`$ is log-concave, with failure on a left interval ending at $`b`$. Write $`\delta=b-a`$. There are a positive integer $`q`$, a positive rational $`\eta`$ and $`c>0`$ such that, throughout a sufficiently small left neighborhood,
```math
 D(a)=c\delta^\eta\big(1+O(\delta^{1/q})\big),\qquad
 \frac{N}{D}=\frac{\eta}{\delta}+O(\delta^{-1+1/q}),\qquad
 \eta\ge1+\frac1{m_{\max}}>1.
```
Here $`m_{\max}`$ is the largest spatial multiplicity of a zero of $`L_b`$. The formula for $`N/D`$ holds at every maximizing pair. In particular the logarithmic divergence in the [integral test](return-chords.md#the-largest-increase-of-the-unsmoothed-score) has coefficient $`\eta`$. Even $`\liminf_{a\uparrow b}(b-a)N/D\le1`$ would exclude such a return. For a log-concave left endpoint approached from the failing right the formula for $`N/D`$ has the opposite sign, with $`\delta=a-b`$.

To prove the expansion, use the uniform tail signs to localize all positive intervals and their endpoints in a common compact set. A positive maximum score difference has two stationary endpoints, so both are roots of $`L_a`$. By the [quasianalytic root construction](transition-branches.md#quasianalytic-root-branches), for $`t=\delta^{1/q}`$ and small positive $`t`$ these roots lie on finitely many quasianalytic graphs extending through zero. Increase $`q`$ if necessary to cover all zeros of $`L_b`$ simultaneously. The ordering of real roots stabilizes. Each candidate difference of endpoint scores and each pairwise difference of candidates is quasianalytic in $`t`$. Their ordering also stabilizes, since a nonzero germ has a first nonzero Taylor coefficient. Thus $`D`$ agrees with one of these functions on the whole punctured neighborhood. It vanishes at zero by continuity and is positive for positive $`t`$. Coordinate division gives $`D=t^jG(t)`$ with $`j\ge1`$ integral and smooth $`G(0)>0`$. Differentiating this factorization proves both expansions with $`\eta=j/q`$. Equal maximizing candidates have the same germ there.

The exponent also equals the exponent of the total positive curvature in the [opening-order formula](transition-branches.md#contacts-and-opening-orders). Indeed each positive component contributes its integral of $`L_a`$ as a score difference. Thus $`D`$ lies between the largest of the component integrals and their sum, and their number is bounded. To bound $`\eta`$ below, fix disjoint neighborhoods of the finitely many zeros $`x_i`$ of $`L_b`$. There $`L_b(x)\le-c_i|x-x_i|^{m_i}`$, with $`m_i`$ the even order of the zero. The common spatial cutoff and the strict sign elsewhere imply all positive components near $`b`$ lie in these neighborhoods. Parameter differentiability gives $`\sup |L_a-L_b|\le C\delta`$ on the compact set. Consequently $`[L_a]_+`$ has height at most $`C\delta`$ and occupies total length $`O(\delta^{1/m_{\max}})`$. Integrating gives the asserted bound on $`D`$ and therefore on $`\eta`$.

## The known opening in the symmetric family

Use the scale $`48Y_a`$ of the [certified split responses](split-response.md#what-the-split-terms-do-at-the-known-contact). At the unique contact $`(a_*,x_*)`$ put $`d=\partial_a L(a_*,x_*)>0`$ and $`\gamma=-L_{xx}(a_*,x_*)/2>0`$. Set $`\delta=a-a_*>0`$. The only positive interval has endpoints $`l,h=x_*\mp\sqrt{d/\gamma}\sqrt\delta+O(\delta)`$, respectively. This follows by setting $`x=x_*+\sqrt{\delta}\,z`$ and applying the implicit function theorem to $`\delta^{-1}L`$, whose leading term is $`d-\gamma z^2`$. Its integral gives
```math
 D(a)=\frac43\,d\sqrt{d/\gamma}\,\delta^{3/2}+O(\delta^2),\qquad
 \lim_{a\downarrow a_*}\delta\,\frac{N}{D}=-\frac32 .
```
In particular $`D/(h-l)\sim(2/3)d\delta`$. The mean value theorem turns each smooth spatial response $`e`$ into a pole coefficient $`-3e'(a_*,x_*)/(2d)`$ for $`\delta(e(l)-e(h))/D`$. At the contact the derivative of the score response for a signed density variation $`H`$ is $`(H/f)''=(H''-2rH'+r^2H)/f`$, since $`L=0`$. Thus for the inverse transform of the root residual this derivative is precisely the certified root projection. The derivative for the descendants is obtained by subtracting the root from the full response. The split integral gives continuity of the root response and its spatial derivatives here. The two child transforms have uniform exponential decay at their scaled frequencies, and the root beta weight and its logarithmic score are uniformly integrable. For $`A`$ the corresponding coefficient is $`3V'L_{xx}/(4d)`$, by applying the mean value theorem to $`r_a''`$.

The following are bounds for the limits after multiplication by $`\delta`$. All intervals are open. Write $`e_0`$ for the root part of $`e_a`$, and $`e_{>0}=e_a-e_0`$ for the descendants.

| Quotient | Exact interval from the certified boxes | Decimal enclosure |
| --- | --- | --- |
| $`A/D`$ | $`(13245/7981,13275/7979)`$ | $`(1.659,1.664)`$ |
| $`(e_0(l)-e_0(h))/D`$ | $`(32910/7981,32940/7979)`$ | $`(4.123,4.129)`$ |
| $`(e_{>0}(l)-e_{>0}(h))/D`$ | $`(-31665/7979,-31635/7981)`$ | $`(-3.969,-3.963)`$ |
| $`(e_a(l)-e_a(h))/D`$ | $`(1275/7981,1305/7979)`$ | $`(0.159,0.164)`$ |
| $`N/D`$ | $`\{-3/2\}`$ | exact |

For the exact arithmetic, the input interval for $`10^7d`$ is $`(7979,7981)`$. The intervals for $`10^6`$ times the variance, root, descendant and full curvature contributions are $`(883,885)`$, $`(-2196,-2194)`$, $`(2109,2111)`$ and $`(-87,-85)`$. Multiply each bound by $`15`$, divide by the appropriate endpoint of $`(7979,7981)`$ and reverse the sign for each residual. These calculations use the joint normalization of the [root certificate](../results/root-response.txt) and the [signs at the critical contact](split-response.md#what-the-split-terms-do-at-the-known-contact).

Before the variance term is subtracted, the positive part of the residual divided by $`D`$ already has a nonintegrable pole at this actual opening. At the root alone its residue exceeds twice that of the full variance term. The descendants cancel most of the root contribution. Subtracting $`A`$ leaves the negative residue $`-3/2`$. Whether the compensated quotient can have a positive pole below $`a_*`$ remains open.
