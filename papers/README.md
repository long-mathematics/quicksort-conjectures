# Quicksort manuscripts

**8 December 2026 · Hexagon has published Papers 1 and 2. Paper 3 awaits moderator review.** Each paper stands on its own. The audits for [Papers 1 and 2](../audit/manuscripts.md) and [Paper 3](../audit/convergence-rates.md) identify the results used from each source and the limits of the proposed theorems.

| Paper | Read | Submitted source | Edit |
|---|---|---|---|
| 1. Sharp Left-Tail Bounds for the Limiting Quicksort Distribution | [PDF](../output/pdf/quicksort-left-tail.pdf) | [Source ZIP](../output/hexagon/quicksort-left-tail.zip) | [main.tex](left-tail/main.tex) |
| 2. Convolution Roots and Excess Sign Changes of the Quicksort Density | [PDF](../output/pdf/quicksort-sign-changes.pdf) | [Source ZIP](../output/hexagon/quicksort-sign-changes.zip) | [main.tex](sign-changes/main.tex) |
| 3. Sharp Kolmogorov and Wasserstein Rates for Quicksort | [PDF](../output/pdf/quicksort-convergence-rates.pdf) | [Source ZIP](../output/hexagon/quicksort-convergence-rates.zip) | [main.tex](convergence-rates/main.tex) |

The later [shape manuscript](../output/pdf/quicksort-shape.pdf) extends Papers 1 and 2. It is a separate research draft with a [verifier](shape/REPRODUCE.txt) and [audit](../audit/shape.md). The abstracts below describe the submitted versions.

## Paper 1

**Abstract for submission.** For the limiting centered and scaled Quicksort comparison count, we prove a bounded error estimate for the double logarithm of the reciprocal left-tail probability. The same estimate holds for the density and for the tail suprema of its fixed derivatives, answering a question of Fill and Hung. A short proof allows the tolerance at nearly balanced splits to vary with depth. A recursion stopped by weight yields eventual positivity of each fixed density derivative on the left and asymptotic ratios for consecutive derivatives. The double logarithms share a continuous periodic correction. Whether it is constant remains open.

**Suggested keywords** — Quicksort, left tail, smoothing transform, large deviations, density derivatives.

The elementary result ends on page 3. The longer argument proves the pointwise results, the vanishing limit in Fill and Hung's Remark 5.2 and a one-sided bound on the scale of the proposed prefactors. For the development history see [balanced splits](../notes/limit-law.md), [dyadic limits](../notes/left-refinement.md) and [stopped trees](../notes/left-derivatives.md).

## Paper 2

**Abstract for submission.** The limiting law of the centered Quicksort comparison count divided by the input size has no convolution root of integer order greater than one. Its eleventh density derivative changes sign at least thirteen times. The number of sign changes of the nth derivative minus n tends to infinity. The two finite tests have integer witnesses with rational error bounds. Divergence follows from a separate classification. Among strictly positive real analytic Schwartz densities with all exponential moments, precisely the polynomial multiples of Gaussian densities have bounded excess. The eventual excess then equals the polynomial degree.

**Suggested keywords** — Quicksort, convolution roots, cumulants, bell-shaped densities, sign changes.

The argument uses Janson's published bound, so it can be read independently of paper 1. All six witness polynomials and the arithmetic are printed in Section 5. The [certificate verifier](../scripts/check_paper2.py) reads the tables directly. See the [cross-checks](../scripts/check_paper2_cross.py), [saved results](../results/paper2.txt) and [earlier sign-change note](../notes/sign-changes.md).

## Paper 3

**Abstract for submission.** For the centered Quicksort comparison count divided by the input size $`n`$, we prove that the Kolmogorov distance and every Wasserstein distance of fixed finite order to the limiting law are asymptotic to positive constants times $`(\log n)/n`$. This establishes the rates proposed by Fill and Janson. We identify the constants in terms of the limiting density and obtain uniform first corrections for both the distribution function and the lattice probabilities. A martingale coupling determines the Fourier correction. To control optimal transport in the tails, we extract a smooth component at a random scale with a bounded inverse moment.

**Keywords** — Quicksort, Wasserstein distance, Kolmogorov distance, local limit theorem, optimal transport.

Theorem 1 is on page 2. Sections 2–4 derive the signed corrections and Kolmogorov constant. Sections 5–7 prove the optimal transport bound and identify its constant. Section 8 distinguishes the next lattice correction from the question of relative tail error. See the [development note](../notes/rates.md), [final proof and citation audit](../audit/convergence-rates.md) and [finite-law checks](../results/transport.txt).

## Hexagon submissions

All three submissions compiled successfully. Publication and mathematical peer review are separate from [Hexagon moderation](https://hexagonmath.org/about).

| Paper | Hexagon ID | Received (UTC) | Subject / cross-list | Status on 8 Dec 2026 |
|---|---|---|---|---|
| 1. Left-tail bounds | [2612.00776v1](https://hexagonmath.org/2612.00776v1) | 8 Dec 2026, 06:34 | math.PR / cs.DS | Published 8 Dec 2026 |
| 2. Convolution roots and sign changes | [2612.00777v1](https://hexagonmath.org/2612.00777v1) | 8 Dec 2026, 06:39 | math.PR / cs.DS | Published 8 Dec 2026 |
| 3. Convergence rates | `2612.00784` | 8 Dec 2026, 07:11 | math.PR / cs.DS | Awaiting moderator review |

All three submissions list **Christopher D. Long** as sole contributor, name OpenAI Codex, and use [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The declarations report primarily AI-generated text and no human verification at submission.

Each archive contains a single pdfLaTeX file with an embedded bibliography. The submitted sources are pinned for [Papers 1 and 2](https://github.com/long-mathematics/quicksort-conjectures/tree/f630caef5fcb7b899e22815881bcd58aca46f13e/output/hexagon) and [Paper 3](https://github.com/long-mathematics/quicksort-conjectures/blob/ad40503192298e310741d7998282770a2f4a136e/output/hexagon/quicksort-convergence-rates.zip). The source hash prefixes in all three Hexagon inventories matched the reviewed files. The three private compile previews matched the local PDFs in extracted text and rendered pixels across all 32 pages at 104 dpi.

For Paper 3, the submitted reading copy differed from the preview only by the stamp `hexagon:2612.00784v1` in the left margin of page 1. We verified both the extracted words and the location of all changed pixels at 104 dpi. The inventory showed matching SHA-256 prefixes for both `main.tex` (`ea71f517b3db7ecf`) and the ZIP (`670a0127fe8084eb`).

## Reproduction

Run from the repository root with Python 3.10 or newer. The build needs pdfLaTeX with the packages listed in each preamble, Latin Modern and Poppler tools. The arithmetic checks use only the Python standard library.

```sh
python3 papers/build.py
python3 scripts/check_paper2.py --tex papers/sign-changes/main.tex --compare
python3 scripts/check_paper2_cross.py
```

The [build script](build.py) extracts each new ZIP in an empty directory, runs pdfLaTeX three times with shell escape disabled and checks references, warnings, embedded fonts and external link targets. It writes the three PDFs and three ZIPs listed above. Fixed timestamps make repeat builds comparable on a given toolchain. The [repository test suite](../REPRODUCE.md) includes both arithmetic checks.
