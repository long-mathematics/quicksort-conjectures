# First-pivot mixtures for ordinary Quicksort

Recovered December 2026 derivation. Both children use ordinary random-pivot Quicksort.

## 1. An exact, natural two-component mixture

Let $Z$ be the ordinary centered Quicksort limit. Its distributional equation is
$$
Z\overset d=
UZ_1+(1-U)Z_2+g(U),
\qquad
g(u)=1+2u\log u+2(1-u)\log(1-u),
$$
where $Z_1,Z_2$ are independent copies of $Z$, independent of $U\sim\operatorname{Unif}(0,1)$. This equation, together with zero mean and finite variance, characterizes the law.

Now consider two variants:

- **Median first:** choose the median of three randomly sampled keys as the first pivot, then use ordinary Quicksort in both children.
- **Extreme first:** choose the minimum or maximum of three randomly sampled keys, with equal probability, as the first pivot, then use ordinary Quicksort in both children.

Normalize both comparison counts by subtracting the **ordinary Quicksort expectation** and dividing by $n$. Denote their limiting densities by $f_M$ and $f_E$.

Their limiting first-pivot fractions have densities
$$
q_M(u)=6u(1-u)
$$
and
$$
q_E(u)=\frac32\bigl(u^2+(1-u)^2\bigr),
\qquad 0<u<1.
$$

The crucial elementary identity is
$$
\frac13q_M(u)+\frac23q_E(u)
=
2u(1-u)+u^2+(1-u)^2
=1.
$$

For fixed $u$, let $k_u$ be the density of
$$
uZ_1+(1-u)Z_2+g(u).
$$
Then
$$
f(x)=\int_0^1k_u(x)\,du,
$$
whereas
$$
f_M(x)=\int_0^1q_M(u)k_u(x)\,du,
\qquad
f_E(x)=\int_0^1q_E(u)k_u(x)\,du.
$$
Integrating the elementary identity against $k_u(x)$ proves
$$
\boxed{\displaystyle f=\frac13f_M+\frac23f_E.}
$$

There is a direct probabilistic explanation. Start with an ordinary uniform first pivot and sample two additional keys. Within that triple, the chosen pivot is the median with probability $1/3$, and an extreme with probability $2/3$. Conditioning on these events produces the two component laws. Any additional comparisons needed to select the first pivot contribute only $O(1)$, which disappears after division by $n$.

### These are genuinely different component distributions

The distinction is visible in their exact moments. Put
$$
v=\operatorname{Var}(Z)=7-\frac{2\pi^2}{3}.
$$
For any independent pivot fraction $V$, the corresponding root-modified limit
$$
X_V=VZ_1+(1-V)Z_2+g(V)
$$
satisfies
$$
\mathbb EX_V=\mathbb Eg(V)
$$
and
$$
\operatorname{Var}(X_V)
=
v\,\mathbb E\!\left[V^2+(1-V)^2\right]
+\operatorname{Var}(g(V)).
$$

Evaluating these beta integrals gives:

| Law | Mean | Variance |
|---|---:|---:|
| Median first | $-1/6$ | $\displaystyle \frac{1241}{180}-\frac{2\pi^2}{3}\approx0.3147081771$ |
| Extreme first | $1/12$ | $\displaystyle \frac{5063}{720}-\frac{2\pi^2}{3}\approx0.4522081771$ |
| Ordinary Quicksort | $0$ | $\displaystyle 7-\frac{2\pi^2}{3}\approx0.4202637326$ |

The mixture mean is indeed
$$
\frac13\left(-\frac16\right)
+\frac23\left(\frac1{12}\right)=0.
$$
The weighted component variances, plus the between-component variance $1/72$, recover $v$.

The centering matters: if we centered each variant by its *own* expectation, the mixture formula would require corresponding translations. Also, these components differ from the limits obtained by using median-of-three or extreme-of-three pivots at **every** recursive node.

### What this decomposition accomplishes

It gives two independently specified algorithms whose limits mix to ordinary Quicksort. That is more informative than simply conditioning $Z$ on being positive or negative.

It does not, however, immediately simplify the density. In fact,
$$
\frac34\le q_E(u)\le\frac32
$$
implies the pointwise bounds
$$
\boxed{\displaystyle
\frac34f(x)\le f_E(x)\le\frac32f(x).
}
$$
Thus the extreme-first component retains both of Quicksort’s tail behaviors, up to constant factors. It carries much of the original analytic complexity.

## 2. Why the familiar named distributions cannot be exact components

There is a simple necessary condition that is unusually restrictive here.

Suppose
$$
f=p\,h+(1-p)\,k,\qquad 0<p<1.
$$
Then, for every Borel set $A$,
$$
p\,\Pr(H\in A)\le\Pr(Z\in A).
$$
In particular,
$$
p\,\Pr(H\le-x)\le\Pr(Z\le-x),
\qquad
p\,\Pr(H\ge x)\le\Pr(Z\ge x).
$$

**Every positive-weight component must have both tails no heavier than the corresponding Quicksort tails, up to a constant factor.** Positive mixture weights cannot cancel an unwanted tail.

The established left-tail bound gives
$$
\Pr(Z\le-x)\le
\exp\!\left[-c e^{\lambda x}\right]
$$
for sufficiently large $x$, some $c>0$, and
$$
\lambda=\frac{\log2}{2\log2-1}
\approx1.7943497248.
$$
The right tail satisfies
$$
\log\Pr(Z\ge x)
=
-x\log x-x\log\log x+O(x).
$$
Thus the left tail is doubly exponentially thin; the right tail is thinner than every exponential but substantially heavier than a Gaussian tail.

Comparing these with the elementary tail formulas for standard families gives the following exclusions:

| Proposed component | Why it cannot have positive mixture weight |
|---|---|
| Any nondegenerate Gaussian | Its left tail is much too heavy. |
| Logistic, Laplace, Student, or Cauchy | Their left tails are much too heavy. |
| Ordinary maximum-type Gumbel | Its left tail has the right broad form, but its right tail is exponential and too heavy. |
| Reflected Gumbel | Its left tail is exponential and too heavy. |
| Shifted gamma or exponential | Its right tail is exponential and too heavy. |
| Shifted lognormal | Its right tail is too heavy. |
| Reflected gamma or lognormal | Its left tail is too heavy. |

These statements allow arbitrary fixed locations and nonzero scales, with reflection handled as indicated.

The conclusion is stronger than “two Gaussians do not work”:

> **An exact mixture representation of Quicksort cannot contain even one nondegenerate Gaussian component with positive weight, whatever the other component is.**

The same reasoning excludes each of the other listed components individually. A two-component fit could still approximate the central density well; an exact representation has to survive these tail tests.

There is no universal impossibility theorem for unspecified “natural distributions.” Every nondegenerate continuous law admits many decompositions into conditional laws. The substantive question is whether the components have recognizable definitions that make the original distribution easier to understand.

## 3. The Dickman possibility is more interesting—and admits a sharper exclusion

For your interests in probability and number theory, the generalized Dickman family is a much more plausible candidate than a Gaussian or gamma family.

The ordinary Dickman law arises naturally as a limiting comparison-cost distribution for Quickselect near an endpoint. Its moment generating function is
$$
\mathbb E e^{tD}
=
\exp\!\left(
\int_0^t\frac{e^s-1}{s}\,ds
\right).
$$

Let
$$
D_2=D^{(1)}+D^{(2)}
$$
for independent ordinary Dickman variables. This is the generalized Dickman law with parameter $2$. Then
$$
\log\mathbb E e^{tD_2}
=
2\int_0^t\frac{e^s-1}{s}\,ds.
$$

Define
$$
J(t)=2\int_1^t\frac{e^s}{s}\,ds.
$$
For $t\ge1$,
$$
\log\mathbb E e^{tD_2}
=
J(t)-2\log t+C_D
$$
for a constant $C_D$.

This is promising at first sight because Quicksort has the same leading positive-transform growth $J(t)\sim2e^t/t$. But Fill and Hung proved the stronger bound
$$
\boxed{\displaystyle
\log\psi_Z(t)\le J(t)-t^2+At,
\qquad t\ge1,
}
$$
for some finite constant $A$. Their matching lower bound gives
$\log\psi_Z(t)=J(t)-t^2+O(t)$.

That $-t^2$ term gives a useful corollary.

### No shifted standard-scale Dickman-$2$ component is possible

Suppose, for some $a\in\mathbb R$ and $p>0$,
$$
\mathcal L(Z)
=
p\,\mathcal L(a+D_2)+(1-p)\nu.
$$
Positivity of the mixture forces
$$
\psi_Z(t)\ge
p\,e^{at}\mathbb E e^{tD_2}.
$$
Hence
$$
\frac{\psi_Z(t)}
{e^{at}\mathbb E e^{tD_2}}\ge p.
$$

But the transform formulas give
$$
\frac{\psi_Z(t)}
{e^{at}\mathbb E e^{tD_2}}
\le
\exp\!\left(
-t^2+(A-a)t+2\log t-C_D
\right)
\longrightarrow0.
$$
This is a contradiction.

Therefore,
$$
\boxed{\displaystyle
\text{No translate of standard-scale }D_2
\text{ can occur with positive mixture weight in }Z.
}
$$

This argument does not exclude every rescaling or every other Dickman parameter. Its significance is that it eliminates the especially natural candidate whose **leading transform growth matches Quicksort exactly**.

The broad description “Gumbel-like on the left and Dickman-like on the right” is useful intuition. It does not imply that the density is an additive mixture of those laws. The next transform term already distinguishes them.

One might instead truncate the components and splice a Gumbel left side to a Dickman right side. That could be an approximation, but an exact splice with a pure Gumbel density on an open left interval is also impossible: the Quicksort density is real analytic, so agreement there with a constant multiple of an analytic Gumbel density would force agreement everywhere, contradicting the right tail.

## 4. There is a genuine Gumbel connection already present in your repository

Your [limit-law calculations](https://github.com/long-mathematics/quicksort-conjectures/blob/main/notes/limit-law.md) use
$$
B(t)=e^{2\gamma_Et}\Gamma(1+2t)\psi_Z(t).
$$
This has a direct probabilistic interpretation.

Let $G$ be an independent standard Gumbel variable, with mean $\gamma_E$, and define
$$
R=Z-2(G-\gamma_E).
$$
Equivalently, if $E\sim\operatorname{Exp}(1)$ is independent of $Z$, then
$$
R=Z+2(\log E+\gamma_E).
$$
Consequently,
$$
\mathbb E e^{tR}
=
e^{2\gamma_Et}\Gamma(1+2t)\psi_Z(t)
=B(t),
\qquad t>-\frac12.
$$

Hoffman and Kuba explicitly study this transformed law. Its cumulants are rational; in particular,
$$
\operatorname{Var}(R)=7.
$$
The reflected Gumbel cumulants cancel the zeta terms in the Quicksort cumulants.

So a named distribution really does interact cleanly with the Quicksort law in your existing calculations. The operation here is **convolution with a reflected Gumbel**. It produces a new law with simpler cumulants. It does not identify $R$ as an elementary named distribution, and recovering $Z$ from $R$ uses the same Gumbel variable, so it does not produce independent summands for $Z$.

This also clarifies the relevance of your [convolution-root tests](https://github.com/long-mathematics/quicksort-conjectures/blob/main/audit/limit-law.md). Those address representations by **adding independent variables**. A mixture selects one component according to a random label. Excluding convolution roots does not exclude mixtures.

## 5. How to test a proposed simpler pair rigorously

For a candidate
$$
\mu=p\mu_1+(1-p)\mu_2,
$$
there are two useful tests beyond matching a plot or a finite list of moments.

### Exact representation: test the fixed-point equation

Write
$$
\phi(t)=p\phi_1(t)+(1-p)\phi_2(t).
$$
If the candidate has mean zero and finite variance, it is exactly the Quicksort law if and only if
$$
\boxed{\displaystyle
\phi(t)=
\int_0^1
e^{it g(u)}
\phi(ut)\phi((1-u)t)\,du
\quad\text{for every }t\in\mathbb R.
}
$$

The right side is nonlinear in the candidate mixture. Matching low moments gives necessary conditions, but the functional identity is what would establish the representation.

### Approximation: bound the fixed-point residual

Let $T\mu$ denote the result of applying the Quicksort smoothing transform to independent variables with law $\mu$. On centered finite-variance laws, the standard coupling gives
$$
W_2(T\mu,T\nu)
\le\sqrt{\frac23}\,W_2(\mu,\nu).
$$
This is the contraction underlying the classical approximation theory.

Since $T\mathcal L(Z)=\mathcal L(Z)$, the triangle inequality yields
$$
W_2(\mu,\mathcal L(Z))
\le
W_2(\mu,T\mu)
+\sqrt{\frac23}\,W_2(\mu,\mathcal L(Z)).
$$
Therefore,
$$
\boxed{\displaystyle
W_2(\mu,\mathcal L(Z))
\le
\frac{W_2(\mu,T\mu)}{1-\sqrt{2/3}}
=
(3+\sqrt6)\,W_2(\mu,T\mu).
}
$$

A rigorously bounded residual would turn a proposed two-component fit into a certified approximation, with multiplier approximately $5.44949$.

For the exact structural question, the median-first/extreme-first identity is a concrete affirmative answer. The more ambitious target is to find **simpler independent descriptions of those components, or another pair with comparable algorithmic meaning**. The tail and transform obstructions above substantially narrow which familiar distributions could participate.

[Exact check of the pivot identity and means](verify_first_pivot.py), added during recovery. Run with Python 3 and SymPy.
