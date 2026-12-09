# Audit of the Beta(2,2) left-tilt curvature continuation

Let `β=12/7`, `k(s)=log E exp(-sX)`, and

\[
A(s)=s\exp\{k(s)-\beta s\log s\},\qquad B(s)=-\log A(s).
\]

The exact split-transform equation is

\[
s^2A(s)=6e^{-s}(A*A)(s),\qquad
B''(s)=\beta/s+1/s^2-k''(s).
\]

## The harmonic convolution inequality and the endpoint issue

For positive `s` at which `B''>0` on `(0,s)`, let `R` have density proportional to `A(r)A(s-r)` on `(0,s)`. Then

\[
B''(s)\ge -2/s^2+
\mathbb E\frac{B''(R)B''(s-R)}{B''(R)+B''(s-R)}.
\tag{1}
\]

This is the Brascamp–Lieb convolution inequality. There is a real endpoint subtlety at parameter 2: `A(r)~r`, `B'(r)~-1/r`, and the formal expressions `E B''(s-R)` and `Var(B'(s-R))` are each infinite. Their difference must not be used without regularization.

A rigorous justification of (1) is as follows. On every compact subinterval of `(0,s+ε)`, approximate `B` by smooth strictly convex potentials on the whole real line that agree with `B` on an exhausting sequence of compact intervals. Extend them convexly outside these intervals so their exponentials have negligible mass on the negative half-line and integrable tails at positive infinity. For these regularized potentials, differentiation and the usual one-dimensional Brascamp–Lieb inequality give

\[
[-\log(A_\varepsilon*A_\varepsilon)]''(s)
\ge \mathbb E_\varepsilon
\frac{B_\varepsilon''(R)B_\varepsilon''(s-R)}
{B_\varepsilon''(R)+B_\varepsilon''(s-R)}.
\]

The convolutions converge locally uniformly to `A*A`, hence their logarithmic second derivatives converge in the sense of distributions. On each compact interior interval of child locations, the nonnegative integrand agrees eventually with the original integrand; passing first on those intervals and then exhausting `(0,s)` gives the lower bound by Fatou. The original logarithmic convolution curvature is continuous by the exact transform identity, so the distributional inequality implies the pointwise inequality. This proves (1) without subtracting divergent quantities. Only convexity in a neighborhood of `(0,s)` is needed; outside that neighborhood one may use a convex extension.

## Checked continuation constants

Put

\[
c=\beta-.29=997/700.
\]

Assume the finite certificates give `r k''(r)<.29` through 128 and `r k''(r)<.29−1.2/r` on `[40,128]`. At a putative first contact beyond 128 with `s k''(s)=.29−1.15/s`, all smaller arguments satisfy

\[
B''(r)>c/r,
\]

and for children at least 40,

\[
\frac1{B''(r)}\le\frac{r-\delta(r)}c,
\quad
\delta(r)\ge
\begin{cases}
2.2/(c+2.2/40)>1.48,&40\le r\le128,\\
2.15/(c+2.15/128)>1.49,&r\ge128.
\end{cases}
\]

Consequently the harmonic term in (1) is at least `c/s` always, and at least `c/s+2c(1.48)/s²` when both children are at least 40.

The conditional potential `Q(r)=B(r)+B(s-r)` is symmetric about `s/2` and satisfies `Q''≥4c/s`. Thus the absolute displacement `|R−s/2|` is stochastically dominated by the absolute value of a centered normal with variance `s/(4c)`: the ratio of its folded density to the folded Gaussian density is nonincreasing. At `s=128`, the standardized bad-event threshold is

\[
z=(s-80)\sqrt{c/s}>5.06.
\]

Mills' bound `2(2π)^(-1/2)e^(-z²/2)/z` is less than `5·10^(-7)`, and this threshold increases with `s`. Hence for every `s≥128`,

\[
\Pr\{\min(R,s-R)<40\}<10^{-6}.
\]

Putting these bounds in (1),

\[
B''(s)>
\frac c s+
\frac{2c(1.48)(1-10^{-6})-2}{s^2}
>
\frac c s+\frac{2.15}{s^2}.
\]

This contradicts the proposed contact. The strict finite seed at 128 starts the continuation. Therefore, **conditional on the stated finite certificates**, the global variance continuation is rigorous with the claimed constants.
