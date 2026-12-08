# Log-concavity fails for concentrated beta splits

**Research note · 8 December 2026.** This argument and its interval calculation await independent review. They do not use the Quicksort shape manuscript.

Let $`U\sim\operatorname{Beta}(\alpha,\alpha)`$ with $`\alpha>0`$. Set $`H=-U\log U-(1-U)\log(1-U)`$ and $`\mu=\mathbb E H`$. The binary split-tree path-length limit $`X_\alpha`$ is the unique centered finite-variance solution of
```math
 X_\alpha\ \stackrel d=\ U X_\alpha^{(1)}+(1-U)X_\alpha^{(2)}+1-H/\mu,
```
where the copies are independent of each other and of the split. See [Broutin and Holmgren, Theorem 2.1](https://arxiv.org/pdf/1102.2541#page=6), which also gives the moment bounds needed below. Ordinary Quicksort has $`\alpha=1`$.

**Theorem.** Log-concavity of the density of $`X_\alpha`$ fails at $`\alpha=35`$. It also fails for every sufficiently large real $`\alpha`$. The two claims have separate proofs. No threshold or loss of unimodality is asserted.

## A moment obstruction

For a real random variable $`Z`$, write $`m_j(Z)=\mathbb E[Z^j]/j!`$. If its density is log-concave and $`m_5,m_7>0`$, then
```math
 m_5 m_7\le m_6^2.
```
Indeed, the positive half-line moments $`p_j=\mathbb E[(\max(Z,0))^j]/j!`$ satisfy $`p_5p_7\le p_6^2`$ by applying [Bobkov and Madiman, Corollary 3.2](https://arxiv.org/pdf/1012.5457#page=8) to the conditional law given $`Z>0`$. The two odd moments are bounded above by their positive parts and $`m_6\ge p_6`$.

For a direct proof, take $`g(x)=A e^{-b x}`$ on $`x>0`$ matching the fifth and sixth moments of the density $`f`$ there. Such $`A,b>0`$ exist since the ratio of the raw sixth to fifth moments of $`g`$ is $`6/b`$. The set where $`f>g`$ is an interval by log-concavity. Unless $`f=g`$ almost everywhere on this half-line, $`f-g`$ must have both signs and cannot change sign only once, since $`x^5(f-g)`$ integrates to zero against both $`1`$ and $`x`$. Thus there are endpoints $`0<r<s<\infty`$ with $`(x-r)(x-s)(f-g)\le0`$. Integrating against $`x^5`$ bounds the seventh moment by that of $`g`$, giving the inequality because the normalized moments of $`g`$ form a geometric progression.

Use the affine variable $`Z_\alpha=4\alpha\mu X_\alpha+2`$. Log-concavity would be preserved by this change of scale and origin. The shift makes a violation visible already at order seven.

## An explicit finite parameter

At $`\alpha=35`$ the [interval calculation](../scripts/check_beta_shape.py) proves positivity of the three moments and
```math
 1.00020240552<\frac{m_5(Z_\alpha)m_7(Z_\alpha)}{m_6(Z_\alpha)^2}<1.00020240554 .
```
This contradicts the moment obstruction. Here is the coefficient computation in detail.

Let $`M(t)=\mathbb E e^{t\mu X_\alpha}`$ and use formal series through degree seven. With $`\psi=\Gamma'/\Gamma`$, differentiation of the beta integral gives $`\mu=\psi(2\alpha+1)-\psi(\alpha+1)`$. Define
```math
 B_i(x)=\frac{\Gamma(\alpha+i+x)}{\Gamma(\alpha)},\qquad
 C_n(x)=\frac{\Gamma(2\alpha)}{\Gamma(2\alpha+n+x)}.
```
The fixed-point equation gives
```math
 [t^n]e^{-\mu t}M(t)=
 \sum_{i+j=n}[x^i y^j] M(x)M(y)B_i(x)B_j(y)C_n(x+y).
```
Indeed, condition on $`U`$ and expand the product of $`M(tU)e^{tU\log U}`$ and $`M(t(1-U))e^{t(1-U)\log(1-U)}`$. At bidegree $`(i,j)`$ the expectation of $`U^{i+x}(1-U)^{j+y}`$ is precisely the gamma product displayed above.

The first two coefficients of $`M`$ are $`1,0`$. At degree $`n\ge2`$ set the unknown coefficient temporarily to zero. Divide the right side minus the left side by $`1-2B_n(0)C_n(0)=1-\mathbb E[U^n+(1-U)^n]>0`$ to recover it. Finally $`m_j(Z_\alpha)=[t^j]e^{2t}M(4\alpha t)`$. All series operations use outward ball arithmetic at 512-bit precision. Only the coefficients through degree seven enter, so no analytic truncation estimate is needed.

Use Python with `python-flint==0.9.0` and run from the repository root.

```sh
python3 scripts/check_beta_shape.py
```

The [recorded output](../results/beta-shape.txt) gives the moment enclosures. The script checks the inequalities before printing its conclusion.

## The limit as the split concentrates

For $`W_\alpha=Z_\alpha-2`$ the toll in the recurrence is $`G_\alpha-\mathbb E G_\alpha`$, where $`G_\alpha=4\alpha(\log 2-H)`$. Put $`R=(2U-1)^2`$ and $`T=2\alpha R`$. A change of variables gives $`R\sim\operatorname{Beta}(1/2,\alpha)`$. For every positive integer $`j`$,
```math
 \mathbb E T^j=\prod_{i=0}^{j-1}\frac{2i+1}{1+(2i+1)/(2\alpha)}
 \longrightarrow (2j-1)!! .
```
Thus $`T`$ converges in moments and in distribution to a chi-square variable $`Q`$ with one degree of freedom, whose moment generating function exists near zero. The entropy expansion gives
```math
 G_\alpha=T\sum_{k=0}^\infty\frac{R^k}{(k+1)(2k+1)}.
```
The coefficients sum to $`2\log 2`$, so $`0\le G_\alpha-T\le(2\log 2-1)T^2/(2\alpha)`$. It follows that the centered toll converges in moments to $`Q-1`$. Joint moments with $`U`$ converge too, since $`U\to1/2`$ in every finite moment and the toll moments are bounded.

The normalized variables $`W_\alpha`$ therefore converge in moments and distribution to
```math
 Y=\sum_{k=0}^\infty 2^{-k}\sum_{i=1}^{2^k}(Q_{ki}-1)
 \ \stackrel d=\ \tfrac12(Y_1+Y_2)+Q-1,
```
with independent chi-square inputs and independent terms on the right of the distributional equation. The series converges in mean square because the level variances are $`2^{1-k}`$. Its log moment generating function near zero is
```math
 \log\mathbb E e^{tY}=\sum_{k\ge0}2^k
 \left[-2^{-k}t-\tfrac12\log(1-2^{1-k}t)\right].
```
The sum converges locally uniformly for $`|t|<1/2`$ by the quadratic remainder. A slightly larger absolute argument gives uniform integrability for exponentials of the partial sums. This also establishes moment determinacy. To see moment convergence of $`W_\alpha`$, expand its recurrence at each integer order $`n\ge2`$. The coefficient of the unknown moment after rearrangement tends to $`1-2^{1-n}>0`$ and all other terms converge by induction from orders zero and one. These limiting moments are exactly those of $`Y`$, proving the claim by the method of moments.

Put $`a_n=m_n(Y+2)`$. Differentiation of the generating function gives $`a_0=1`$ and
```math
 n a_n=2a_{n-1}+\sum_{j=2}^n
 \frac{2^{j-1}}{1-2^{1-j}}a_{n-j}.
```
Thus $`a_5,a_6,a_7>0`$ and
```math
 \frac{a_5a_7}{a_6^2}=\frac{8271034775028}{8151545143903}>1.
```
The strict violation persists for every sufficiently large $`\alpha`$ by moment convergence. This argument uses no interval computation.
