# Log-concavity between ordinary and median-of-three Quicksort

**Conjecture.** For every real $`1\le a\le2`$, the centered path-length limit with homogeneous $`\mathrm{Beta}(a,a)`$ splits has a globally log-concave density. A stronger version asks for strictly negative log curvature at every position. The [endpoint proofs and stability theorem](beta-right-curvature.md) give the stronger conclusion on open intervals around both 1 and 2. Whether these intervals connect remains open.

The [pointwise split-recursion certificate](beta-interior-window.md) proves strict negative log curvature on $`[-67/32,33/8]`$ for every real parameter in this interval, with the same normalization as below. It also proves that each density has a unique global maximum and that this interval contains over 97.45% of its mass.

Here is a uniform necessary test for the conjecture. Let $`Z=4\mu_a X_a`$, where $`X_a`$ is the centered path-length limit and $`\mu_a=\mathbb EH(U)`$ is the mean split entropy. Write $`f`$ for the density of $`Z`$ and $`r=(\log f)'`$ for its score. For any nonzero real polynomial $`P`$, let $`\mathrm{Cov}_P`$ denote covariance under the probability density proportional to $`P^2 f`$. The quantity below is unchanged by positive affine changes of coordinates when the polynomial is composed with the inverse coordinate change.

**Computer-assisted theorem.** Throughout the entire real interval $`1\le a\le2`$, every nonzero polynomial $`P`$ of degree at most 12 satisfies
```math
 -\mathrm{Cov}_P(Z,r(Z))>\frac1{40}.
```
By the [polynomial characterization](beta-matrix.md#a-one-variable-criterion), a failure of log-concavity has some polynomial with negative left side. Every such witness in this parameter range must therefore have degree at least 13. The certificate covers all real parameter values between its sampling nodes and all coefficients of the test polynomial. [Verifier](../scripts/check_beta_one_to_two.py) · [Transcript](../results/beta-one-to-two.txt)

## A quadratic form for two independent copies

Write $`x,y`$ for two independent copies of $`Z`$ inside expectations. For a symmetric polynomial $`h(x,y)`$ set
```math
 F(h)=\tfrac12\mathbb E(\partial_x-\partial_y)\big[(x-y)h(x,y)^2\big].
```
Integrating by parts gives $`F(h)=-\mathbb E[(x-y)(r(x)-r(y))h^2]/2`$, using the exponential decay of the density and its derivatives. For $`h(x,y)=P(x)P(y)`$, division by $`\mathbb E h^2`$ gives precisely the negative covariance in the theorem. We certify the stronger bound $`F(h)>\mathbb E h^2/40`$ for all nonzero symmetric polynomials of degree at most 12 in each variable.

Use $`m_n=\mathbb E Z^n`$. The linear functional on $`h^2`$ defining $`F(h)-\mathbb E h^2/40`$ sends a monomial $`x^i y^j`$ to
```math
 B_{ij}=\left(1-\tfrac1{40}+\tfrac{i+j}{2}\right)m_i m_j
 -\tfrac12\big(i m_{i-1}m_{j+1}+j m_{i+1}m_{j-1}\big),
```
with terms of zero multiplier omitted. In the basis $`(x^iy^j+x^jy^i)/2`$, $`0\le j\le i\le12`$, the entry for $`(i,j),(k,l)`$ is $`(B_{i+k,j+l}+B_{i+l,j+k})/2`$. Thus a real symmetric matrix of order 91 is sufficient. Moments through order 25 give all its entries.

## The error between parameter nodes

Divide $`[1,2]`$ into 32 equal closed panels. On the Bernstein ellipse of parameter 8 about any one panel, write $`z=p+is`$ for the split parameter. The ellipse has $`p>0.9`$ and $`|s|<0.1`$, by its semiaxes. For the normalized complex beta measure $`P_z`$, its total variation is at most $`1.1`$, and its variation measure is a constant times the real $`P_p`$. Indeed the constant is the reciprocal modulus of the characteristic function of $`\log(U(1-U))`$ under $`P_p`$ at $`s`$. Center this variable and use $`\cos t\ge1-t^2/2`$. Its variance is $`2\psi_1(p)-4\psi_1(2p)\le2(p^{-2}+p^{-1})`$ by differentiating the beta integral and bounding the trigamma series by its first term plus an integral. These inequalities give the claimed bound. The complex toll $`T=4(\int H\,dP_z-H)`$ has mean zero and modulus below 6, while $`q_2(p)=\mathbb E_p[U^2+(1-U)^2]<0.7`$.

On the disk $`|w|\le1/100`$, each finite-depth transform $`M_z(w)`$ satisfies $`|M_z(w)-1|\le128|w|^2`$. Start with zero children. If the bound holds for the child transforms, expand $`e^{wT}`$ to first order, use centering and multiply the two child bounds at $`wu,w(1-u)`$. The coefficient of $`|w|^2`$ is at most
```math
 1.1 e^{6/100}\left(18+128(0.7)+\frac{128^2}{16\cdot100^2}\right)<128 .
```
Here $`u^2(1-u)^2\le1/16`$. Cauchy's bound gives $`|m_n(z)|\le2n!100^n`$. For real parameters the trees converge in mean square, and the uniform exponential bound at both real ends of the disk gives moment convergence. For complex parameters the finite-depth moments are holomorphic by integration against the beta density. Normal families and the identity theorem give holomorphic extensions of the limiting moments with the same bounds on each ellipse. Consequently
```math
 |B_{ij}(z)|\le M_{ij}=4(1+i+j)(i+j)!100^{i+j}.
```

On each panel the verifier evaluates the real moments by the [gamma recurrence](../scripts/beta_transform_coefficients.py) at the 288 Chebyshev roots with 520-bit ball arithmetic. In the coordinate mapping the panel to $`[-1,1]`$, the interpolation error for $`B_{ij}`$ is at most $`4M_{ij}8^{-288}/(1-1/8)`$. To see this, the degree-$`n`$ Chebyshev coefficient for $`n\ge1`$ has modulus at most $`2M_{ij}8^{-n}`$ by Cauchy's estimate on the ellipse. On the root grid a higher Chebyshev mode aliases to zero or a signed lower mode of supremum at most one, by the cosine formula. Summing the resulting error gives the stated bound.

Retain the interpolation coefficients through degree 56, adding the sum of absolute values of the discarded coefficients to the error. After mapping the panel to $`[0,1]`$ the verifier converts the retained polynomial to the Bernstein basis of degree 56. For a monomial $`t^k`$ the $`j`$-th control coefficient is $`\binom{j}{k}/\binom{56}{k}`$ when $`j\ge k`$, and zero otherwise. The Bernstein basis functions are nonnegative and sum to one. At each real parameter the true matrix is therefore a convex combination of control matrices, each perturbed by the same matrix of entry errors at that parameter. The verifier allows the full error independently in each control entry and checks that every successive symmetric elimination pivot is strictly positive. All 1,824 interval matrices pass, proving the theorem.

## Numerical curvature on a central interval

A separate Fourier calculation estimates the actual log curvature on 201 equally spaced positions from $`{-1.5}`$ to $`3.5`$ in the $`Z=4\mu_a X_a`$ units, at 17 equally spaced parameters from 1 to 2. The maximum over all 3,417 sampled pairs is approximately $`-0.0965`$. At the midpoint parameter $`a=3/2`$, the maximum over the 201 positions is approximately $`-0.1212`$. The two resolutions agree to within $`0.00004`$ on the maximum for each parameter. These are numerical estimates on a grid. The later [interval proof](beta-interior-window.md) covers this entire rectangle and extends its spatial range.

The calculation iterates the characteristic-function split equation on a real frequency grid with Gauss–Jacobi split quadrature, six-point polynomial interpolation at the child frequencies and recentering at zero. It then inverts for the density and its first two derivatives. The two runs use 96 and 160 split nodes, frequency spacings 0.08 and 0.05, and cutoffs 45 and 55. Run the probe with NumPy and SciPy. [Numerical probe](../scripts/probe_beta_one_to_two.py)

## What a failure would require

Let $`L(a,x)=(\log f_a)''(x)`$. The uniform left and right tail results give one compact spatial interval containing every nonnegative curvature point for $`1\le a\le2`$. Endpoint strictness, joint smoothness and the extreme value theorem imply that any failure has a positive maximum with
```math
 1 < a < 2,\qquad L(a,x)>0,\qquad \partial_a L(a,x)=\partial_x L(a,x)=0 .
```
Conversely any such point is a failure. For the stronger conjecture one must also exclude a stationary maximum of height zero. The pointwise theorem puts any such maximum outside $`[-67/32,33/8]`$. The sign on the intervening regions between that interval and the uniform tails remains open. [Uniform tail bounds](beta-right-curvature.md) · [Parameter regularity](parameter-count.md)
