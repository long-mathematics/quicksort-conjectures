# Log-concavity with one beta parameter fixed at one

Use $`U\sim\mathrm{Beta}(1,b)`$, $`V=1-U`$, $`H=-U\log U-V\log V`$, $`\mu=\mathbb EH`$. Write $`X_b`$ for the centered path-length limit and $`Y_b=\mu X_b`$ for its entropy normalization. The [split equation](asymmetric-beta.md) has independent child copies with weights $`U,V`$ and toll $`1-H/\mu`$ in path-length units.

The density is strictly log-concave in open intervals of $`b`$ around 1 and 2. At both central values the law is ordinary Quicksort, since the symmetrized split density is $`b(u^{b-1}+(1-u)^{b-1})/2`$, identically one in both cases. The [two tail estimates and stability theorem](asymmetric-beta.md) supply the neighborhoods and strictly negative log curvature in both sufficiently distant tails for each fixed $`b>0`$. The question of global log-concavity for every $`b>0`$ remains open. The [failure region near the diagonal](asymmetric-beta-concentration.md) does not reach this line.

## As the second parameter decreases to zero

In entropy units $`Y_b`$ converges to the same [critical beta-splitting law](beta-zero.md) as under symmetric $`\mathrm{Beta}(b,b)`$ splits. The convergence holds for all moments and for densities with each fixed spatial derivative, uniformly on the line with every fixed exponential weight. In particular the [endpoint certificate](beta-zero-window.md) gives, for all sufficiently small positive $`b`$,
```math
 (\log f_{Y_b})''(x)<-0.1124\quad (-13/4\le x\le5),\qquad
 \Pr(-13/4\le Y_b\le5)>0.99945 .
```
Consequently a failure at the endpoint law would imply failure for every sufficiently small positive $`b`$, by convergence of the curvature at a point of strict violation.

To verify the transfer, the symmetrized split measure divided by $`b`$ is
```math
 \nu_b(du)=\tfrac12(u^{b-1}+v^{b-1})\,du,\qquad v=1-u .
```
For $`0<b\le1`$ its density is at most $`1/(2uv)`$ and tends pointwise to that function. Its mass on $`[1/4,3/4]`$ is at least $`1/2`$, and $`\int2uv\,d\nu_b=2/((b+1)(b+2))\ge1/3`$. These are the measure bounds used in the [endpoint exponential-moment argument](beta-zero.md#uniform-exponential-moments). In detail, dominated convergence against $`H+uv`$ gives $`\mu/b\to\zeta(2)`$, bounded $`\mathrm{Var}(H)/b`$ and the same limit of the compensated split integral. The lower bound for $`\int2uv\,d\nu_b`$ gives the uniform negative quadratic coefficient of the comparison at small tilt. For tilt bounded away from zero, the limiting measure has infinite mass, giving the same strict comparison at large comparison constant. This proves uniform exponential moments on every compact tilt interval. In the [moment identification](beta-zero.md#identification-by-moments), the bracket is dominated by $`C(H+uv)`$, so every subsequential transform satisfies the same limiting equation and triangular moment recurrence. The entire transform uniquely determines the limit.

For the [uniform Fourier estimate](beta-zero.md#a-uniform-fourier-bound-despite-rare-balanced-splits), convergence and positive tilted variances provide the starting frequency interval. On bounded real tilts the split measure is reweighted by a factor uniformly bounded above and away from zero. The middle half of the split interval has probability at least a constant times $`b`$, and for $`w=\min(u,v)`$ the possible loss from small children satisfies $`t\int_{tw<h} w\,dP_b=O(bh)`$ for $`t>4h`$, by the density upper bound. These are exactly the gain and loss estimates in the first-contact argument there. Hence the tilted transforms have uniform exponential Fourier decay, and inversion gives the stated derivative convergence. Positivity of the limiting density on the certified compact interval allows passage to log curvature.

## As the second parameter increases to infinity

In the original path-length units,
```math
 \frac{X_b}{\sqrt{b/2}}\ \Longrightarrow\ \mathcal N(0,1),
 \qquad \frac{\mathrm{Var}(X_b)}{b/2}\longrightarrow1 .
```
This describes the central fluctuations. Weak convergence alone gives no sign for the curvature of the finite-parameter densities.

Write $`C=1-H/\mu`$, $`W=(b+1)U`$, $`A=1-W`$ and $`L=\log(b+1)`$. For $`b\ge1`$ the variables $`W`$ have mean one and uniformly bounded fixed moments, since $`\Pr(W>w)\le e^{-w/2}`$ for $`w\ge0`$. As $`0\le-v\log v\le u`$ we have $`(b+1)H=WL+R`$ with $`|R|\le W|\log W|+W`$. Thus $`\|R\|_2=O(1)`$, $`(b+1)\mu=L+O(1)`$ and $`\|C-A\|_2=O(1/L)`$. The split recursion gives
```math
 \mathrm{Var}(X_b)=\frac{\mathbb EC^2}{1-\mathbb E(U^2+V^2)}
 =\frac{(b+1)(b+2)}{2b}\,\mathbb EC^2 .
```
Since $`\mathbb EA^2=b/(b+2)`$, the variance asymptotic follows.

Follow the child with weight $`V`$ at every split. For the independent splits along this path put $`P_0=1`$, $`P_i=\prod_{k=1}^i V_k`$. Attaching independent copies $`X_i`$ on the other children gives a coupling with
```math
 X_b=\sum_{i\ge1}P_{i-1}(C_i+U_iX_i),\qquad
 Z_b=\sum_{i\ge1}P_{i-1}A_i .
```
For each fixed $`b`$, the unexpanded subtree has mean-square contribution $`(\mathbb EV^2)^n\mathrm{Var}(X_b)\to0`$. The weighted differences in the two series are martingale differences, and $`X_i`$ is centered and independent of its split. Since $`\mathbb EV^2=b/(b+2)`$ and $`\mathbb EU^2=2/((b+1)(b+2))`$,
```math
 \frac{\mathbb E|X_b-Z_b|^2}{b/2}
 =\frac{\mathbb E(C-A)^2+\mathbb EU^2\,\mathrm{Var}(X_b)}
 {(b/2)(1-\mathbb EV^2)}
 =O(L^{-2}+b^{-1}).
```

The product $`P_i=e^{-T_i}`$ uses the arrivals $`T_i`$ of a rate-$`b`$ Poisson process because $`-\log V`$ is exponential of rate $`b`$. Telescoping $`\sum_iP_{i-1}U_i=1`$ gives $`Z_b=\sum_{i\ge1}e^{-T_i}-b`$. Before centering, this is the generalized Dickman distribution of parameter $`b`$, the sum of the points of a Poisson process on $`(0,1)`$ with intensity $`b\,dy/y`$. [Poisson representation](https://projecteuclid.org/journals/electronic-journal-of-probability/volume-25/issue-none/Convergence-to-scale-invariant-Poisson-processes-and-applications-in-Dickman/10.1214/20-EJP482.pdf#page=16)

For $`s_b=\sqrt{b/2}`$, the log characteristic function of $`Z_b/s_b`$ is $`b\int_0^1(e^{ity/s_b}-1-ity/s_b)\,dy/y=-t^2/2+O(|t|^3/\sqrt b)`$, by Taylor's formula. This proves the Gaussian limit, which transfers to $`X_b/s_b`$ by the mean-square bound.
