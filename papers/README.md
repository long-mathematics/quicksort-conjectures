# Quicksort manuscripts

**8 December 2026 · Drafts for contributor review.** Each paper stands on its own. The [proof and citation audit](../audit/manuscripts.md) identifies the results used from each source and the limits of the proposed theorems.

| Paper | Read | Upload source | Edit |
|---|---|---|---|
| 1. Sharp Left-Tail Bounds for the Limiting Quicksort Distribution | [PDF](../output/pdf/quicksort-left-tail.pdf) | [Source ZIP](../output/hexagon/quicksort-left-tail.zip) | [main.tex](left-tail/main.tex) |
| 2. Convolution Roots and Excess Sign Changes of the Quicksort Density | [PDF](../output/pdf/quicksort-sign-changes.pdf) | [Source ZIP](../output/hexagon/quicksort-sign-changes.zip) | [main.tex](sign-changes/main.tex) |

## Paper 1

**Abstract for submission.** For the limiting centered and scaled Quicksort comparison count, we prove a bounded error estimate for the double logarithm of the reciprocal left-tail probability. The same estimate holds for the density and for the tail suprema of its fixed derivatives, answering a question of Fill and Hung. A short proof allows the tolerance at nearly balanced splits to vary with depth. A recursion stopped by weight yields eventual positivity of each fixed density derivative on the left and asymptotic ratios for consecutive derivatives. The double logarithms share a continuous periodic correction. Whether it is constant remains open.

**Suggested keywords** — Quicksort, left tail, smoothing transform, large deviations, density derivatives.

The elementary result ends on page 3. The longer argument proves the pointwise results, the vanishing limit in Fill and Hung's Remark 5.2 and a one-sided bound on the scale of the proposed prefactors. For the development history see [balanced splits](../notes/limit-law.md), [dyadic limits](../notes/left-refinement.md) and [stopped trees](../notes/left-derivatives.md).

## Paper 2

**Abstract for submission.** The limiting law of the centered Quicksort comparison count divided by the input size has no convolution root of integer order greater than one. Its eleventh density derivative changes sign at least thirteen times. The number of sign changes of the nth derivative minus n tends to infinity. The two finite tests have integer witnesses with rational error bounds. Divergence follows from a separate classification. Among strictly positive real analytic Schwartz densities with all exponential moments, precisely the polynomial multiples of Gaussian densities have bounded excess. The eventual excess then equals the polynomial degree.

**Suggested keywords** — Quicksort, convolution roots, cumulants, bell-shaped densities, sign changes.

The argument uses Janson's published bound, so it can be read independently of paper 1. All six witness polynomials and the arithmetic are printed in Section 5. The [certificate verifier](../scripts/check_paper2.py) reads the tables directly. See the [cross-checks](../scripts/check_paper2_cross.py), [saved results](../results/paper2.txt) and [earlier sign-change note](../notes/sign-changes.md).

## Hexagon preparation

The draft byline is **Christopher D. Long**. Each manuscript discloses AI assistance in proof development, writing and checking. Before deposit, the contributor should review the proofs, confirm authorship and attribution, and choose a distribution license. No ORCID or license is assumed. These are internal reviews and no deposit is recorded here.

Use one ZIP per work at [Hexagon](https://hexagonmath.org/submit). Each contains just one pdfLaTeX file with an embedded bibliography. The PDFs are previews. The verification code stays in this repository. [Hexagon's requirements](https://hexagonmath.org/about) describe contributor identification through ORCID, permitted uploads, licensing and account limits.

## Reproduction

Run from the repository root with Python 3.10 or newer. The build needs pdfLaTeX with the packages listed in each preamble, Latin Modern and Poppler tools. The arithmetic checks use only the Python standard library.

```sh
python3 papers/build.py
python3 scripts/check_paper2.py --tex papers/sign-changes/main.tex --compare
python3 scripts/check_paper2_cross.py
```

The [build script](build.py) extracts each new ZIP in an empty directory, runs pdfLaTeX three times with shell escape disabled and checks references, warnings, embedded fonts and external link targets. It writes the two PDFs and two ZIPs listed above. Fixed timestamps make repeat builds comparable on a given toolchain. The [repository test suite](../REPRODUCE.md) includes both arithmetic checks.
