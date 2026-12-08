# Quicksort manuscripts

**8 December 2026 · Hexagon has published Papers 1–3. Paper 4 is under review.** Each paper stands on its own. The audits for [Papers 1 and 2](../audit/manuscripts.md), [Paper 3](../audit/convergence-rates.md) and [Paper 4](../audit/shape.md) identify the results used from each source and the limits of the proposed theorems.

| Paper | Read | Submitted source | Edit |
|---|---|---|---|
| 1. Sharp Left-Tail Bounds for the Limiting Quicksort Distribution | [PDF](../output/pdf/quicksort-left-tail.pdf) | [Source ZIP](../output/hexagon/quicksort-left-tail.zip) | [main.tex](left-tail/main.tex) |
| 2. Convolution Roots and Excess Sign Changes of the Quicksort Density | [PDF](../output/pdf/quicksort-sign-changes.pdf) | [Source ZIP](../output/hexagon/quicksort-sign-changes.zip) | [main.tex](sign-changes/main.tex) |
| 3. Sharp Kolmogorov and Wasserstein Rates for Quicksort | [PDF](../output/pdf/quicksort-convergence-rates.pdf) | [Source ZIP](../output/hexagon/quicksort-convergence-rates.zip) | [main.tex](convergence-rates/main.tex) |
| 4. Strict Log-Concavity, Derivative Zeros, and Periodic Tail Asymptotics of the Limiting Quicksort Density | [PDF](../output/pdf/quicksort-shape.pdf) | [Source ZIP](../output/hexagon/quicksort-shape.zip) | [main.tex](shape/main.tex) |

Paper 4 develops the shape and tail questions left open by Papers 1 and 2. The abstracts below describe the submitted versions.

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

## Paper 4

**Submitted abstract.** The limiting density of the centered Quicksort comparison count divided by the input size has strictly negative logarithmic curvature everywhere. This answers the unimodality and log-concavity questions of Fill and Janson. We count all real zeros of the first eight derivatives. The first seven have the minimum possible number, while the eighth has ten simple zeros. We also obtain multiplicative equivalents for both tails. On the left, the double logarithm of the reciprocal density has a nonconstant periodic correction with least period 2 log 2 − 1, ruling out a constant in a formal asymptotic prediction of Knessl and Szpankowski. The proof combines Fourier inversion under exponential tilting, a stopped splitting tree, a delay equation and rigorous interval computations.

**Keywords** — Quicksort, log-concavity, unimodality, bell-shaped densities, tail asymptotics, computer-assisted proof.

Theorem 1 on page 1 gives strict log-concavity. Theorem 2 on page 13 counts the real zeros of the first eight derivatives. Theorem 3 begins on page 16 and gives the left-tail oscillation. Section 8 treats the right tail, curvature and extensions to other splitting laws. The Dirichlet result has explicit variance and Fourier hypotheses.

[Proof and citation audit](../audit/shape.md) · [Verifier at the cited revision](https://github.com/long-mathematics/quicksort-conjectures/tree/87d9bcde699a65d9fc0776a891936ac61f7529fc/papers/shape/verify) · [Instructions](shape/REPRODUCE.txt) · [Saved comparisons](shape/CHECKS.txt)

## Hexagon submissions

All four submissions compiled successfully. Publication and mathematical peer review are separate from [Hexagon moderation](https://hexagonmath.org/about).

| Paper | Hexagon ID | Received (UTC) | Subject / cross-list | Status on 8 Dec 2026 |
|---|---|---|---|---|
| 1. Left-tail bounds | [2612.00776v1](https://hexagonmath.org/2612.00776v1) | 8 Dec 2026, 06:34 | math.PR / cs.DS | Published 8 Dec 2026 |
| 2. Convolution roots and sign changes | [2612.00777v1](https://hexagonmath.org/2612.00777v1) | 8 Dec 2026, 06:39 | math.PR / cs.DS | Published 8 Dec 2026 |
| 3. Convergence rates | [2612.00784v1](https://hexagonmath.org/2612.00784v1) | 8 Dec 2026, 07:11 | math.PR / cs.DS | Published 8 Dec 2026 |
| 4. Shape and tails | `2612.00792v1` | 8 Dec 2026, 09:27 | math.PR / cs.DS | Under review |

All four submissions list **Christopher D. Long** as sole contributor, name OpenAI Codex, and use [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The declarations report primarily AI-generated text and no human verification at submission.

Each archive contains a single pdfLaTeX file with an embedded bibliography. The submitted sources are pinned for [Papers 1 and 2](https://github.com/long-mathematics/quicksort-conjectures/tree/f630caef5fcb7b899e22815881bcd58aca46f13e/output/hexagon) and [Paper 3](https://github.com/long-mathematics/quicksort-conjectures/blob/ad40503192298e310741d7998282770a2f4a136e/output/hexagon/quicksort-convergence-rates.zip). The source hash prefixes in the first three Hexagon inventories matched the reviewed files. Their three private compile previews matched the local PDFs in extracted text and rendered pixels across all 32 pages at 104 dpi.

For Paper 3, the submitted reading copy differed from the preview only by the stamp `hexagon:2612.00784v1` in the left margin of page 1. We verified both the extracted words and the location of all changed pixels at 104 dpi. The inventory showed matching SHA-256 prefixes for both `main.tex` (`ea71f517b3db7ecf`) and the ZIP (`670a0127fe8084eb`).

Hexagon received [Paper 4’s source archive](https://github.com/long-mathematics/quicksort-conjectures/blob/be782350d6f426754995e9c692afd61f2f332fb9/output/hexagon/quicksort-shape.zip) at 09:27:56 UTC on 8 December 2026. The static preflight had no warnings. The private compile preview matched the local PDF in extracted text and rendered pixels on all 26 pages at 104 dpi. The submitted copy compiled successfully.

| Paper 4 integrity check | SHA-256 |
|---|---|
| ZIP, local and uploaded | 89355efb09a19cb95753fbfbf687d5764d2a991638be5f6de75a322634b706e9 |
| Expanded main.tex, local and uploaded | 7e832ddc987f1eeb4a6df70c57891fc0a64502b8ab0644df6f2d77ee7050879f |
| Source tree from the Hexagon receipt | cd549c45e9fff679c6f93afa6d49786f6300da826c4ef94ca5a457d7605ba07a |

## Reproduction

Run from the repository root with Python 3.10 or newer. The build needs pdfLaTeX with the packages listed in each preamble, Latin Modern and Poppler tools. The two Paper 2 arithmetic checks use the Python standard library. Paper 4 has a separate [FLINT-based verification procedure](shape/REPRODUCE.txt).

```sh
python3 papers/build.py
python3 scripts/check_paper2.py --tex papers/sign-changes/main.tex --compare
python3 scripts/check_paper2_cross.py
```

The [build script](build.py) extracts each new ZIP in an empty directory, runs pdfLaTeX three times with shell escape disabled and checks references, warnings, embedded fonts and external link targets. For Paper 4 it first combines the local TeX sections into one submission file. It writes all four PDFs and source ZIPs listed above. Fixed timestamps make repeat builds comparable on a given toolchain. The [repository test suite](../REPRODUCE.md) includes both arithmetic checks.
