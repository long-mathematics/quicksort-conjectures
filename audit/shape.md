# Audit of the limiting Quicksort density proof

**8 December 2026 · Baseline 17f42ed · Internal AI-assisted review**

[Expanded manuscript](../output/pdf/quicksort-shape.pdf) · [Source](../papers/shape/main.tex) · [Reproduction](../papers/shape/REPRODUCE.txt) · [Check output](../papers/shape/CHECKS.txt)

## Verdict

I found no error that invalidates the original proof of strict log-concavity or its mode bracket. I rebuilt the baseline from an archive of the commit and reran the expanded suite in a separate empty working directory. Both completed successfully. The original theorem ends in Section 5. It does not depend on the new derivative counts, asymptotic formulas or Dirichlet extension.

The principal residual risk is the translation from analytic inequalities to a substantial program using FLINT and Arb. The runs share the moment recursion, some transform evaluations and arithmetic libraries. Multiple runs detect implementation and parameter errors, but give less assurance about a common mathematical error. This remains a computer-assisted research draft awaiting independent review.

## What was challenged

| Step | Possible failure | Audit result |
|---|---|---|
| Tilted inversion | Differentiating a tilt selected as a function of position adds spurious terms. | Freeze the tilt before differentiating. The exponential changes the log density by an affine function, so the second logarithmic derivative agrees at every point. The strict inequality for the tilted second derivative is sufficient. |
| Negative-tilt curvature | The convolution input is nonzero at zero. Differentiation through the boundary can lose terms. | Adding a reciprocal barrier kills boundary terms. Splitting the integral at half the mass before passing to the limit keeps both derivatives on a factor away from zero. Fatou applies to the nonnegative harmonic-mean integrand. The normal comparison is used after proving the lower curvature bound on the two children. |
| Stopped tree | Omitting a large random phase or assuming bounded depth could change the sign. | The active squared mass contracts by a factor at most two thirds per generation. The leaf penalty is first truncated at finite depth. Conditioning additionally on small leaves leaves a random mean whose second moment is below 0.062 times the total mass. The cosine estimate charges that mean and the excess modulus separately. |
| Positive-tilt contour | The branch at zero, moving split point and integration by parts affect boundary contributions. | The deformed contour stays in the right half-plane. Hold the split point fixed during differentiation. The two horizontal pieces and vertical endpoint give the displayed single negative boundary term. Subtracting the real equation cancels the zero-frequency contribution. |
| Continuation | An inequality at zero frequency is an equality, so a naive first-contact argument need not start. | Use the continuous derivative and quadratic modulus ratios there. At the power-law join the left derivative suffices. The high-frequency contraction uses the previous half-tilt interval for the vertical term. |
| Compact inversion | Samples alone could miss a small region of positive curvature. | The 216 tilt intervals meet at their true mean endpoints. The integration uses enclosures of both endpoints and covers every position between them. Separate interpolation tests cover the complex rectangles. The smallest displayed inversion margin was about 0.00054256. The actual decisions use interval comparisons. |

## Reproducibility changes

- The reader now verifies all 216 center and width pairs against the expected mesh. It also checks the length and range of the 832 high-frequency multipliers.
- The shell driver clears Python optimization and checks that assertions are active. A real-axis bound at three was added for the new interpolation disks.
- The new frequency polynomials are dyadic. The program checks the residual at every node and propagates uniform errors, including contributions from the cell currently being solved. It checks finiteness before maximizing residuals and checks containment when moving coefficient balls between workers.
- The count on the central interval uses a separate unshifted inversion. Every accepted interval has either a strict derivative sign or a strict next-derivative sign and nonzero endpoint signs. The script stops if subdivision cannot decide. The half-line estimates exclude extra roots.

## Strengthenings and cross-checks

**Zeros and peak.** The counts for orders one through eight are 1, 2, 3, 4, 5, 6, 7 and 10. Every zero found is simple. The mode and height each have a bracket of width 10⁻²⁹. As a robustness test, a second inversion at 280 bits with 80 Gauss nodes and degree 80 in the spatial phase reproduced the brackets and classifications obtained at 220 bits with 64 nodes and degree 72. A direct disk calculation on 420 points across the first 20 polynomial cells agreed within 10⁻⁴³. These cross-checks are supplementary. The packaged proof uses the uniform bounds in Section 6.

**Left tail.** The [earlier paper](https://hexagonmath.org/2612.00776v1) allowed a constant periodic correction. Section 7 derives the prefactors by two local limits, using an exact identity for moment generating functions to avoid differentiating a remainder. The two certified transform intervals are disjoint. A separate integral of the first harmonic proves the least period, since two unequal values alone would not determine it. Bounds at the quarter points are extended to the full last unit interval before integrating. The Legendre transform transfers the period and the stationary values to the double logarithm of the density and distribution function. The resulting oscillation exceeds 9 × 10⁻⁹. This conflicts with the constant in the formal prediction as written in [Fill and Hung, equation (1.1)](https://arxiv.org/pdf/1808.00643#page=2). It is consistent with their rigorous bounds. The conclusion concerns the limiting law. It does not justify interchanging the large-input and extreme-tail limits.

**Right tail and extensions.** The right-tail curvature tends to zero. The curvature times the variance at the matching tilt tends to one at both ends. The manuscript gives a quantitative density equivalent up to a positive constant specified by a limit. The strict curvature assertion extends to finite independent sums of affine images of tilted copies. For the symmetric Dirichlet family the convolution identity holds generally, while the local limit result requires the specified parameter, variance bounds and Fourier domination. No universal shape theorem for arbitrary splits follows.

## Priorities for external review

1. Reimplement the compact transform enclosures independently, especially the conversion from normalized moments and the high-frequency block induction.
2. Check the frequency polynomial residual and tail estimates in Section 6. In the ninth-moment bootstrap the part with both arguments at most 120 has cross-section of length at most 120. This detail accounts for the denominator used in the code.
3. Review the dual family, the transfer of periods and the first Fourier coefficient in Section 7 independently. The effect is small enough that routine plots and fits could easily miss it.
4. Derive explicit curvature comparison constants or establish the hypotheses of the Dirichlet extension for a second concrete split law. The growth rate of excess derivative zeros also remains open here.

## Pre-submission review and reference checks

**8 December 2026.** The submission version has 26 pages. It expands the introduction, identifies the two distinct derivative predictions, makes the maximum argument for positive-tilt blocks explicit and includes both endpoint chord errors. The mathematical verifier is unchanged from [87d9bcd](https://github.com/long-mathematics/quicksort-conjectures/tree/87d9bcde699a65d9fc0776a891936ac61f7529fc/papers/shape/verify). A new clean run reproduced every saved comparison after excluding elapsed time. A further calculation of the periodic correction with 420-bit precision, mesh spacing 1/64 and degree 32 also passed. This last calculation shares the first transform disk and the Arb library.

The bibliography has 19 entries and 25 distinct external links. All 12 DOI records were checked against Crossref metadata, including authors, titles, publication venues and available pagination. The build checks citation keys, the exact links in the PDF and font embedding. The following checks address the use of the sources in the proofs.

| Source | Finding |
|---|---|
| Régnier, Theorem 1, and Rösler, Theorems 2.1, 3.1 and 4.2 | The first paper treats path length, with equivalent limiting normalization. The second supplies the centered fixed point, convergence and exponential moments. Hoare is cited for the algorithm. |
| [Fill and Janson](https://arxiv.org/pdf/math/0005235v1#page=3) | Remark 1.1(b) asks the shape questions and (c) discusses the transform ansatz. The reference to Tan and Hadjicostas's Figure 4 follows Remark 1.1(a,b). Theorem 3.1 and Corollary 4.2 give smooth rapid decay and positivity. |
| [Zacharovas](https://arxiv.org/pdf/1605.04018v1#page=2) and [Kwaśnicki and Simon](https://arxiv.org/pdf/1910.07752v1#page=1) | The former proves strip analyticity and writes the frequency convolution immediately before (1). His shift is imaginary. The real-shift argument in Section 7 uses a different transform. The latter paper supplies the convention for strict bell shape. |
| [Long, Paper 1](https://hexagonmath.org/2612.00776v1) and [Paper 2](https://hexagonmath.org/2612.00777v1) | Checked the public v1 texts. Paper 1, Theorem 2, Section 3 and Corollary 11 give the earlier rate, tree, ratios and one-sided bounds. Paper 2, Theorem 1 and Lemma 6 give the earlier count bounds and diagonal recurrence. The current rate agrees with the earlier one by the dyadic limit. |
| [Knessl and Szpankowski](https://dmtcs.episciences.org/252/pdf#page=12), [Janson](https://arxiv.org/pdf/1508.07230v2) and [Fill and Hung](https://arxiv.org/pdf/1808.00643v1#page=3) | The constant in the formal assumption (59) leads to (63) and (86). Janson (1.6) and Fill and Hung (1.1) describe its implications. The nonconstant correction also rules out (1.8) of the latter paper. Their (1.9) follows from the right-tail equivalent. Neither conclusion contradicts a proved bound. |
| [Fill and Hung, full version](https://arxiv.org/pdf/1903.07775v1#page=4) | Remarks 1.4(b,c) and 2.2 give the corrected predictions (1.17), (1.18) and (2.4). The numbering refers to the full version. The ANALCO article is an extended abstract. |
| [Brascamp and Lieb](https://doi.org/10.1016/0022-1236(76)90004-5) and [DLMF](https://dlmf.nist.gov/3.5.v) | The one-dimensional variance argument is proved in the text with the boundary regularization. Gaussian quadrature uses positivity and degree 127 exactness for 64 nodes. |
| [Arb](https://doi.org/10.1109/TC.2017.2690633), [FLINT](https://flintlib.org/) and [python-flint](https://python-flint.readthedocs.io/en/latest/) | The citation for midpoint-radius arithmetic is separate from the two software references. The reproducibility entry links the exact verifier revision. |
