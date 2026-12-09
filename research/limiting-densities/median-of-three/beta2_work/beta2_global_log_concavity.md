# Global strict log-concavity for the Beta(2,2) entropy fixed point

**Computer-assisted research theorem, 8 December 2026.** All individual finite
certificates described below have passed. The integrated run is recorded in
`beta2_global_output.txt`. The proof arguments and arithmetic certificates have
been internally checked; they remain appropriate subjects for independent
mathematical review.

Let \(U\sim\operatorname{Beta}(2,2)\),
\(H(u)=-u\log u-(1-u)\log(1-u)\), and let \(X\) be the centered
finite-variance solution of

\[
 X\overset d=UX_1+(1-U)X_2+1-\frac{12}{7}H(U),
\]

with independent copies independent of \(U\). This is the symmetric
Beta(2,2), or median-of-three, entropy fixed point in the normalization used
by the existing compact theorem. Write \(f\) for its positive smooth density,
\(M(t)=\mathbb E e^{tX}\), and \(\mu(t)=(\log M)'(t)\).

## Theorem

The logarithm of the density has strictly negative second derivative
everywhere:

\[
 \boxed{\quad (\log f)''(x)<0\qquad\text{for every }x\in\mathbb R.\quad}
\]

Consequently the density is strictly log-concave and has a unique mode. The
existing certified mode enclosure therefore identifies its only critical
point:

\[
 -0.1525920397372382794<m<-0.1525920397372382792.
\]

The new assertion is global strict log-concavity. The third-log-derivative
claim in the original compact certificate retains its original compact
domain; no global higher-derivative assertion is made here.

## Four overlapping pieces of the proof

The proof uses one fixed exponential tilt when differentiating the density
at each point. Its four pieces are:

| Piece | Certified range of \(x\) | Proof and finite inputs |
|---|---|---|
| Negative-tilt stopped tree | \(x\le\mu(-128)\) | `beta2_left_tail.md`, `run_beta2_left.py` |
| Original compact inversion | \([-5/4,87/8]\) | `notes/beta2.md`, `check_beta2_compact.py` |
| Positive fixed-tilt inversion | \([\mu(7),\mu(13)]\) | `beta2_positive_finite.md`, `run_beta2_positive.py` |
| Positive-tilt Wronskian continuation | \(x\ge\mu(13)\) | `beta2_right_tail_wronskian.md`, its scalar checker, and the high-frequency argument |

The exact overlap checks give

\[
\begin{aligned}
 \mu(-128)&=-1.1236489248784597663829491313367181066\ldots>-1.25,\\
 \mu(7)&=8.6733617284443566285879042813783572240\ldots<10.875,\\
 \mu(13)&=164.40527231236190658922881657283773954\ldots.
\end{aligned}
\]

There is therefore no gap between the analytic tails and the two finite
inversion intervals. The latter positive interval ends at the exact same
tilted mean at which the right-tail continuation begins. Their union is
the whole real line.

### Negative tilts

For \(A(s)=sM(-s)s^{-(12/7)s}\), the exact auxiliary identity is
\(s^2A(s)=6e^{-s}(A*A)(s)\). The extra factor of \(s\) compared with
ordinary Quicksort changes both the logarithmic curvature and the
Brascamp--Lieb correction. The finite assertions imply the global variance
bound

\[
 s(\log M)''(-s)<.29-1.15/s\qquad(s>128).
\]

Stopping the tilted split tree at mass 128, retaining leaves of masses
32 through 128, and controlling the small leaves gives a strictly positive
Fourier inversion test. The certified positive margin is greater than
1.4893 in its normalized frequency coordinates. Ninety-four real strips
supply all finite variance, characteristic-function modulus, and phase
inputs; a separate scalar ratio certificate controls all omitted
frequencies. This closes the entire left tail, including the interval
previously outside the compact computation.

### Positive tilts

Here the useful convolution is

\[
 F(z)=z^{1+(12/7)z}M(z),\qquad
 I(z)=(F*F)(z)=\frac{z^2e^{-z}}6F(z).
\]

The identity \(I''=F'*F'\) leads to a stable Wronskian equation. It is the
second-order counterpart of the ordinary Quicksort contour calculation.
Finite seeds at tilts 12 through 13, including an explicit residual bound
at tilt 13, continue to every larger tilt. Gaussian comparison on the low
frequencies and a power-six envelope on the intermediate frequencies make
the second derivative of the centered tilted density strictly negative.

The high frequencies are handled separately by the exact deformed-contour
identity. Scalar kernel bounds first continue the base envelope
\(h(y)=(1+y^2/160)^{-5}\). Four bounded majorant iterations supply the
high-frequency seed above frequency 25 for tilts 7 through 8; sixteen
additional transform strips cover frequencies 3.5 through 25 there.
Positive real upper sums then continue

\[
 |C(t,y)|\le .0005e^{7-t}h(y)
\]

through tilt 13, and the analytic smaller-child estimates continue it for
all later tilts above frequency \(7/4\). The same envelope supplies the
omitted tails in 144 fixed-tilt inversion tests joining the original compact
interval to \(\mu(13)\). Their smallest displayed positive margin exceeds
0.0017445.

## Verification and reproduction

Use Python 3 on Linux, `python-flint==0.9.0`, and assertions enabled. Keep the
two directories `beta2_work` and `beta2_right_work` together. From
`beta2_work`, run

```bash
python3 -u run_beta2_global.py
```

The driver checks the left-tail inputs, reruns the original compact verifier,
checks every positive finite seed and inversion inequality, and invokes the
Wronskian and high-frequency scalar verifiers. No plot, floating-point fit,
tail asymptotic, or unproved numerical cutoff is used in place of a strict
interval comparison.

The minimal archive includes only two generated input files,
`moments1000.pickle` and `moments2500.pickle`. Their SHA-256 hashes,
recurrence source, degrees and working precisions are recorded in
`moment_cache_manifest.json`. Every disk transform and finite complex grid
is regenerated on the first run. To force regeneration of these derived
tables on subsequent runs, use `python3 -u run_beta2_global.py
--rebuild-transforms`. To recalculate both moment tables as well, use
`python3 -u run_beta2_global.py --fresh`. `--show-plan` prints either
regeneration policy without altering files or starting the computation.
The 2,500-moment recurrence took approximately 29 minutes in the recorded
environment. The complete successful run in `beta2_global_output.txt` took
219.85 seconds with all its numerical tables already present at launch;
that timing is not a from-scratch runtime. All disk,
interpolation and Fourier errors are retained as interval radii. The
arithmetic checks certify the numerical statements in the analytic proof;
they are not a formal proof-assistant verification of the analytic arguments.

The separate high-frequency proof and its scripts are in `../beta2_right_work`.
The original Beta(2,2) compact verifier has been included without changes
as `check_beta2_compact.py`; the adjustable-precision moment recurrence used
by the new work is the local `scripts/check_beta2.py`.

See `README.md` for the portable directory layout and commands, and
`SOURCE_PROVENANCE.md` for fixed-commit links to the archived source
dependencies. The historical source notes retain their original statements
about unresolved questions; the present theorem supersedes their
Beta(2,2) global-log-concavity status.
