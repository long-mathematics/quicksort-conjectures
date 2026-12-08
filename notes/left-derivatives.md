# Pointwise derivative signs in the left tail

[Paper 1](../papers/left-tail/main.tex) combines these arguments with the balanced-split bound, the consecutive-order limit and a sharper one-sided estimate for the prefactors.

**Proposed proof, 8 December 2026.** [Fill and Hung, Remark 1.3(b)](https://arxiv.org/pdf/1808.00643#page=3) ask about the eventual signs of the density derivatives. The earlier [periodic estimate](left-refinement.md) controls the density and suprema of absolute derivatives. It does not by itself permit differentiation. This note obtains a local ratio for every fixed derivative order by conditioning on a stopped tree.

## Claim and inputs

Let $`X=-Z`$, with density $`h(x)=f(-x)`$, upper tail $`L(x)=F(-x)`$ and log moment generating function $`K`$. Use $`a=2\log 2-1`$, $`b=a/\log 2`$ and the rate function $`I`$ of the [left-tail refinement](left-refinement.md#3-returning-to-probabilities). The proof uses its conclusions that $`I`$ is positive, finite, convex and strictly increasing, $`I(y+a)=2I(y)`$, and, locally uniformly in $`y`$ for $`N=2^m`$,

```math
N^{-1}\log h(ma+y)\longrightarrow -I(y),\qquad
N^{-1}\log L(ma+y)\longrightarrow -I(y). \tag{1}
```

We also use [strict positivity and bounded derivatives](https://arxiv.org/abs/math/0005235) and [all real exponential moments](https://arxiv.org/pdf/1903.07775#page=5). The right-tail equivalents play no role. **For the signs alone**, §§1–3 use only the [elementary balanced-split lower bound](limit-law.md#1-the-left-tail-at-bounded-logarithmic-error) $`h(ma+y)\ge e^{-C_J N}`$ on compact intervals, in place of (1). Choose $`H_0>C_J+2`$ in §2. The finer rate function is needed to identify the equivalent in (2).

**Proposition.** The derivative $`I'`$ exists, is positive and locally Lipschitz. For each fixed integer $`k\ge0`$,

```math
f^{(k)}(-x)\sim I'(x)^k f(-x)
\sim I'(x)^{k+1} F(-x)\qquad(x\to\infty). \tag{2}
```

In particular every fixed derivative of $`f`$ is strictly positive sufficiently far to the left. Since $`I'(x+a)=2I'(x)`$, its scale is $`e^{x/b}`$ times a positive continuous periodic factor. The double-log estimate for the density extends to each pointwise derivative with the same phase. The unresolved constant in [equation (1.8)](https://arxiv.org/pdf/1808.00643#page=3) still requires the phase to be constant.

## 1. Stop by mass, with a deterministic bound on the shift

Start with mass one. At each node split its mass $`w`$ into $`wu,w(1-u)`$ at an independent uniform $`u`$, and add $`-wg(u)`$ to the shift $`A`$, where $`g(u)=1+2u\log u+2(1-u)\log(1-u)`$. Stop a branch when its mass is at most $`1/T`$, for a threshold $`T>1`$. At generation $`j`$ the expected sum of squared masses in the full tree is $`(2/3)^j`$. The probability of any active node there is thus at most $`T^2(2/3)^j`$. The tree is finite almost surely. With leaf masses $`w_i`$ and leaf count $`M`$, conditional on this tree the fixed point construction gives

```math
X=A+\sum_{i=1}^M w_i X_i,\qquad
\sum_i w_i=1,\quad \max_i w_i\le 1/T, \tag{3}
```

with fresh independent copies of $`X`$. More precisely the constructed variable on the right has law $`X`$ after averaging. Stop first at a deterministic depth as well, assigning fresh copies there. Iterating the distributional identity gives the exact law at each depth, and the probability of needing the extra cutoff tends to zero. Each generation has at most $`T`$ active nodes, so $`M`$ is at most one plus $`T`$ times the number of active generations. The geometric bound above yields $`\mathbb E M^q=O_q((T\log(2T))^q)`$ for every fixed positive integer $`q`$.

There is an absolute $`C`$ such that on **every** such finite tree,

```math
A\le b\log T+C. \tag{4}
```

To prove this, measure the mass in units $`1/T`$. For a subtree starting at scaled mass $`t`$, bound its contribution to $`TA`$ by $`B(t)=bt\log t+Ct`$ if $`t>1`$, and by zero otherwise. At a split with both child bounds formally given by the logarithmic formula the slack is

```math
B(t)+t g(u)-B(tu)-B(t(1-u))
=t\big(1-H(u)/\log2\big),
```

where $`H`$ is binary entropy with natural logs. Replacing a child's formula by zero can cost at most $`b\exp(-1-C/b)`$, the maximum of $`-bv\log v-Cv`$ for $`v>0`$. It costs anything only for $`v<e^{-C/b}`$. Choose $`C`$ so this threshold is below $`1/4`$ and twice the maximum cost is below $`1-H(1/4)/\log2`$. Whenever a loss occurs, the split proportion on that side is below $`1/4`$, so the slack pays for both replacements. This proves (4) by induction. Stopping at a fixed depth alone would not give the needed cap on every weight.

## 2. Trees that can be discarded even after differentiation

Work on an arbitrary bounded closed $`y`$-interval $`J`$, using a slightly larger interval for estimates when necessary. Put $`x=ma+y`$ and $`T=N/D`$ for a sufficiently large **fixed** $`D`$. Since $`b\log N=ma`$, (4) gives $`z=x-A\ge1`$ throughout $`J`$. Write $`v_i=Nw_i`$, so $`0<v_i\le D`$ and $`\sum v_i=N`$.

Let $`S=\sum w_iX_i`$ have conditional density $`p`$. For any fixed $`B>0`$,

```math
\Pr(S\ge z/2\mid\text{tree})
\le \exp\left(-NBz/2+\sum_i K(Bv_i)\right).
```

Here $`K(s)/s^2`$ is bounded on each bounded positive interval since $`X`$ is centered. Thus $`\sum K(Bv_i)\le C_{B,D}\sum v_i^2\le C_{B,D}DN`$. Given an arbitrarily large $`H_0`$, first take $`B`$ large, then choose $`\epsilon>0`$ small and $`R`$ large. The bound is at most $`e^{-2H_0N}`$ whenever

```math
\sum_i v_i^2 < \epsilon N\qquad\text{or}\qquad z>R. \tag{5}
```

Call the other trees good at $`y`$. Their definition is used pointwise, never differentiated.

For any fixed $`j\ge0`$, convolution with the summand of largest weight gives $`\|p^{(j)}\|_\infty\le C_j M^{j+1}`$. This justifies differentiating (3) under the tree average. Apply the [half-line interpolation inequality](https://arxiv.org/pdf/1808.00643#page=4) to the survival function of $`S`$ on $`[z/2,\infty)`$ with derivative orders $`j+1`$ and $`2j+2`$. It gives, on (5),

```math
|p^{(j)}(z)|\le C_j M^{j+1}e^{-H_0N}.
```

Take $`H_0>\max_J I+2`$. The moment bound for $`M`$ and (1) now show that the discarded density and the absolute values of its component derivatives contribute exponentially little relative to $`h(x)`$, uniformly on $`J`$. This includes trees with arbitrarily many very small leaves.

## 3. A uniform local estimate on good trees

For a good tree choose $`s`$ by

```math
z=\frac1N\sum_i v_i K'(s v_i). \tag{6}
```

The right side starts at zero and is strictly increasing. At least $`\epsilon N/2`$ of the sum of squares comes from $`v_i\ge\epsilon/2`$, since $`\sum v_i=N`$. Thus there are at least $`\epsilon N/(2D^2)`$ such indices. Since $`K'(t)\to\infty`$ by unbounded support and convexity, and $`1\le z\le R`$, the solution exists and stays between two strictly positive finite constants independent of the tree and $`y`$. For the lower bound use the upper estimate $`K'(sD)`$.

Tilt the independent copies by parameters $`s v_i`$, equivalently tilt $`S`$ by $`Ns`$. Under this law $`S`$ has mean $`z`$. Let $`q`$ be the density of $`\sqrt N(S-z)`$ under the tilt. Then uniformly on good trees,

```math
q(0)=(2\pi V)^{-1/2}+o(1),\qquad
\|q^{(j)}\|_\infty=O_j(1),\qquad
V=N^{-1}\sum_i v_i^2 K''(s v_i)\asymp1. \tag{7}
```

Here and below the constants may depend on the fixed interval and cutoffs. To verify (7), the tilted single-copy parameters range over a compact interval. Third absolute centered moments are uniformly bounded and variances are bounded above and away from zero. Centered characteristic functions $`\chi_\theta(u)`$ therefore have modulus at most $`e^{-c u^2}`$ near zero. On any compact annulus their moduli have a common strict bound below one by positivity of the densities and continuity in both parameters. At infinity they are uniformly $`O(1/|u|)`$ by one integration by parts. Indeed the density and its first derivative decay faster than any exponential in both tails by applying the same half-line inequality to the corresponding tails and using all exponential moments. This gives uniform integrability of the tilted density derivatives.

On a fixed frequency interval, expansion of the product $`\prod_i\chi_{s v_i}(t v_i/\sqrt N)`$ gives $`e^{-Vt^2/2}+o(1)`$ uniformly, since $`\sum v_i^3\le D^2 N`$. For $`|t|\le c_0\sqrt N`$ the product is bounded by $`e^{-c_1t^2}`$ with small fixed $`c_0>0`$. For $`c_0\sqrt N\le |t|\le C_0\sqrt N`$, the product over at least $`c_3 N`$ indices with $`v_i\ge\epsilon/2`$ gives exponential decay in $`N`$. For $`|t|>C_0\sqrt N`$ they give a bound $`(C_2\sqrt N/|t|)^{c_3 N}`$ with $`C_0>2C_2`$. All three bounds are integrable with any fixed polynomial weight for large $`N`$, with the latter two integrals tending to zero. Fourier inversion proves (7), without a bound on the number of tiny summands.

For real $`u`$ the exact change of measure reads

```math
p(z+u)=\sqrt N\exp\left(\sum_i K(sv_i)-Ns(z+u)\right)q(\sqrt N u).
```

By (7), uniformly on good trees for each fixed $`j`$,

```math
\frac{p^{(j)}(z)}{N^j p(z)}=(-s)^j+O_j(N^{-1/2}),\qquad
(\log p)''(z)\ge -C N. \tag{8}
```

The second estimate uses the exact cancellation of the linear tilt in the log curvature. The first estimate alone, together with §2 and $`s`$ bounded away from zero, already gives all the claimed eventual signs without having to identify a limiting slope.

In detail, the good mass weighted by $`p(z)`$ is $`(1+o(1))h(x)`$ by §2. Since the slopes in (8) lie in a fixed compact subset of $`(0,\infty)`$, averaging and reflecting gives

```math
c_j e^{jx/b} f(-x)\le f^{(j)}(-x)\le C_j e^{jx/b} f(-x)
```

for all large $`x`$, by taking $`0\le y\le a`$. In particular the logarithmic slope $`-h'(x)/h(x)`$ is between positive multiples of $`e^{x/b}`$. Integrating the resulting bounds on $`h(x+u)/h(x)`$ over $`0\le u\le e^{-x/b}`$ for a lower bound, and over $`u\ge0`$ for an upper bound, gives $`h(x)/L(x)\asymp e^{x/b}`$. This rough hazard estimate also avoids the periodic limit.

## 4. Differentiability of the rate and concentration of the slopes

Let $`\nu_y`$ be the probability law on trees with weight $`p(x-A)/h(x)`$ relative to the original tree law. For $`H_N(y)=\log h(ma+y)`$, differentiation under the full expectation gives

```math
H_N''(y)=\frac{\mathbb E p''(z)}{h(x)}
-\left(\frac{\mathbb E p'(z)}{h(x)}\right)^2.
```

The bad terms in these two expectations are exponentially negligible. On the good part (8) bounds $`p''/p`$ below by $`(p'/p)^2-CN`$. Cauchy–Schwarz under $`\nu_y`$ bounds the good integral of the squared score below by the square of its good integral, since the good mass is at most one. The good scores are $`O(N)`$, so replacing their integral by the full one in the square costs $`o(1)`$. Thus $`H_N''\ge-C' N`$ uniformly on $`J`$.

It follows that $`H_N/N+C'y^2/2`$ is convex. By (1) the limit $`-I(y)+C'y^2/2`$ is convex there as well. Since $`I`$ is convex, both inequalities on one-sided derivatives force differentiability and $`0\le I'(v)-I'(u)\le C'(v-u)`$ for $`u<v`$ in the interior. The interval was arbitrary. Strict increase and convexity on the entire real line imply $`I'>0`$.

To exclude mixtures of different leading slopes, let $`s=s(y)`$ be as in (6) for a tree good at $`y`$. For sufficiently small fixed $`|d|`$, the same tree at $`y+d`$ still has $`1/2\le z+d\le R+1`$ and the same square-mass bound. Repeating §3 on this enlarged range gives the curvature bound along the entire segment. Consequently

```math
p(z+d)\ge p(z)\exp\{-Nsd-CNd^2-O(\sqrt N |d|)\}.
```

For $`s\ge I'(y)+\eta`$ take $`d<0`$, and for $`s\le I'(y)-\eta`$ take $`d>0`$. Integrate this inequality on the respective sets of good trees and use $`h(x+d)/h(x)=\exp\{-N(I(y+d)-I(y))+o(N)\}`$ from (1). Convexity gives $`I(y+d)-I(y)\ge I'(y)d`$. In either case the posterior mass is bounded by $`\exp\{-N(\eta|d|-Cd^2)+o(N)\}`$. Choose $`|d|`$ small depending on $`\eta>0`$. Thus the slopes concentrate at $`I'(y)`$, uniformly on compact intervals. With (8) and the negligible bad contributions this proves

```math
\frac{h^{(j)}(ma+y)}{N^j h(ma+y)}=(-I'(y))^j+o(1).
```

## 5. Tail ratio and consequences

On $`0\le y\le a`$, the derivative estimate at order one is uniform also on a fixed enlargement. For any fixed small $`\delta>0`$ the integral of $`h`$ from $`x`$ to $`x+\delta`$, divided by $`h(x)/N`$, tends uniformly to $`1/I'(y)`$. Indeed set $`u=N(v-x)`$. The density ratio tends to $`e^{-I'(y)u}`$ on bounded $`u`$-intervals by integrating the log derivative. It is bounded throughout by $`e^{-c u}`$ since $`I'`$ has a positive minimum on the enlarged interval. The remaining $`L(x+\delta)`$ is negligible on this scale by (1) and strict increase. Scaling of $`I'`$ and reflection of the derivatives give (2).

Together with the [right-derivative argument](right-tail.md#6-right-derivatives-via-the-differentiated-integral-equation) and [analyticity in a strip](https://arxiv.org/pdf/1605.04018#page=2), this would imply that each fixed derivative has only finitely many real zeros. Analyticity excludes an accumulation on a compact interval, and the two tail arguments exclude all sufficiently distant zeros. The number of sign changes at order $`k`$ would be $`k+2j_k`$ with $`j_k`$ a nondecreasing sequence of nonnegative integers, diverging by the [sign-polynomial argument](sign-changes.md). These arguments give no effective threshold and do not yet settle unimodality or log-concavity.

## 6. How far this goes toward log-concavity

The argument gives a strict comparison at **every fixed spacing** in the far left tail. For each fixed $`d>0`$ and $`j\ge0`$, with $`g_j(x)=f^{(j)}(-x)`$, we have

```math
\frac{g_j(x-d)g_j(x+d)}{g_j(x)^2}
\le \exp(-c_d e^{x/b})
```

for sufficiently large $`x`$ depending on $`j,d`$. To see the curvature behind this, a maximizing $`t`$ in the definition of $`I(y)`$ is a subgradient of $`I`$ at $`y`$, so it equals $`I'(y)`$. Hence $`\Lambda'(I'(y))=y`$. Apply the [upper bound on increments of the transform slope](left-refinement.md#2-a-second-curvature-inequality) to obtain

```math
I'(y+v)\ge e^{v/2}I'(y)\qquad(v>0).
```

In particular $`I(y+d)+I(y-d)-2I(y)`$ is strictly positive, uniformly away from zero on $`0\le y\le a`$. Now (1) and (2) give $`N^{-1}\log g_j(ma+y)\to-I(y)`$ uniformly on the enlarged interval $`[-d,a+d]`$. Subtract the three limits and use $`N\asymp e^{x/b}`$ to prove the comparison.

The two slopes are inverse functions. In fact $`\Lambda'`$ is onto, and any $`t`$ with $`\Lambda'(t)=y`$ must be the unique maximizing slope above. Local Lipschitz continuity of $`I'`$ gives a lower bound on increments of $`\Lambda'`$ on $`[1,2]`$ proportional to the increment of its argument. By dyadic scaling and adding increments across adjacent dyadic intervals, for an absolute $`c>0`$,

```math
c\log(t/s)\le\Lambda'(t)-\Lambda'(s)\le 2\log(t/s)
\qquad(0 < s < t).
```

These bounds still permit small nonconstant periodic perturbations of the kind in the [phase discussion](left-refinement.md#the-unresolved-step). Also, the fixed-spacing comparison gives no uniform threshold as $`d`$ decreases to zero. It cannot exclude local failures of log-concavity.
