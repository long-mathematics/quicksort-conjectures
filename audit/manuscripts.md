# Proof and citation audit for the two Quicksort manuscripts

**8 December 2026** · [Manuscripts and source archives](../papers/README.md) · [Literature search](../literature/README.md)

This is an internal, AI-assisted review. The two manuscripts develop separate arguments and can be reviewed independently. No priority or external validation is claimed. The source numbers below are local to each paper. PDF page links refer to the versions read. Journal pagination can differ.

## Paper 1 — left tails

[Manuscript](../papers/left-tail/main.tex) · [PDF](../output/pdf/quicksort-left-tail.pdf)

| Reference | Evidence and use |
|---|---|
| 1. Fill and Hung, density bounds | [Theorems 1.1–1.2 and Remark 1.3(b)](https://arxiv.org/pdf/1808.00643v1#page=2) give the earlier bounds, constant prediction and sign question. [Lemma 2.1](https://arxiv.org/pdf/1808.00643v1#page=4) is the half-line interpolation inequality. Lemma 3.1 and Proposition 3.2 give the fixed-tolerance comparison. [Equations (5.1)–(5.2) and Remark 5.2](https://arxiv.org/pdf/1808.00643v1#page=10) distinguish a proposed constant from a difference tending to zero. We use the preprint numbering and give the [journal DOI](https://doi.org/10.1214/19-ECP213). |
| 2. Fill and Hung, open problem | The [full version, p. 5, (1.19)–(1.20)](https://arxiv.org/pdf/1903.07775v1#page=5) asks for matching lower bounds for the density and derivative suprema. The [ANALCO extended abstract](https://doi.org/10.1137/1.9781611975505.9) is a separate publication. The unsigned pointwise display following (1.20) requires care under reflection. Odd derivatives of the reflected distribution function are eventually negative. The paper gives both the magnitude and the correct sign. |
| 6. Knessl and Szpankowski | Checked [equation (63), p. 55](https://dmtcs.episciences.org/252/pdf#page=13) with the transform variable negated and [equation (86), p. 59](https://dmtcs.episciences.org/252/pdf#page=17) with the density argument negated. Integrating the predicted density gives the predicted tail. These formal asymptotics serve as comparisons only. |

### Proof checks

1. **Theorem 1.** The two child arguments stay inside the previous interval on a rectangle of area equal to one twelfth of the tolerance to the power 3/2. The tolerances have finite sum. Their logarithmic costs grow linearly with depth and enter with geometrically decreasing weights. A fixed forward difference bounds a supremum. It makes no pointwise sign assertion.
2. **Proposition 3.** A deterministic generation cutoff justifies the law of the stopped mixture, with independent copies at the leaves. The entropy slack covers both possible small-child errors. Moments of the leaf count justify differentiation before cutting away bad trees. Half-line interpolation halves the exponent of the bad-tree bound, leaving a strict margin over the density lower bound.
3. **Lemma 5.** A positive fraction of the rescaled weights stays bounded away from zero. Compact tilt parameters, uniform third moments, an annulus bound and the integrable derivative estimate give Fourier inversion with every fixed polynomial weight. The log-curvature estimate is uniform on a slightly larger interval, needed later when the evaluation point moves.
4. **Lemmas 6, 8 and 9.** The negative increments of the normalized transform are summable. The split inequality and equality at the midpoint force the asserted concavity after subtraction of the entropy term. Exponential tilting gives a locally uniform tail limit. The lower curvature bound on the entire mixture then gives differentiability of its limiting rate. Comparing nearby densities concentrates the slopes without differentiating any good-tree indicator or asymptotic equivalent.
5. **Corollaries 10 and 11.** The common periodic correction cancels in the consecutive-order difference. The endpoint ratios and mean value theorem give its first-order equivalent. For the upper bound, integrate the tilted density on a symmetric interval of width proportional to the inverse square root of the tilt. Pairing opposite offsets controls the unknown linear term. This removes a square-root loss. A matching lower multiplicative bound, the exact prefactors, constancy of the periodic term and uniform log-concavity remain open here.

## Paper 2 — roots and sign changes

[Manuscript](../papers/sign-changes/main.tex) · [PDF](../output/pdf/quicksort-sign-changes.pdf)

| Reference | Evidence and use |
|---|---|
| 1. Fill | [BIRS slides, 25 October 2016, p. 46](https://archive.birs.ca/files/2016/16w5048/files/Fill.pdf#page=46) ask about infinite divisibility and changes of signs. The separate exclusion of each integer root and divergence of the excess are stronger formulations pursued here. |
| 3. Hennequin | [Printed p. 332, table column 12](https://www.numdam.org/item/ITA_1989__23_3_317_0.pdf#page=17) lists about −0.8591 before variance standardization. The sign was already visible in 1989. Section 5 gives a rational enclosure. This sign alone rules out roots of arbitrarily large order. It leaves fixed small orders to be checked. |
| 6. Hoffman and Kuba | [Theorem 6, preprint v3, p. 28](https://arxiv.org/pdf/1906.08347v3#page=28) records the rational-plus-zeta cumulant formula and credits Hennequin's thesis. We could not inspect the thesis directly. The paper credits it through this source and derives the diagonal recurrence and error bounds in full. The [journal version](https://doi.org/10.1007/s00605-021-01533-9) has different pagination. |
| 4 and 9. Hirschman, Kwaśnicki and Simon | [Theorem 1.3 and Corollary 1.4](https://arxiv.org/pdf/1910.07752v1#page=3) give the bell-shape context and divisibility implication. The [integrable case, (2.8)–(2.9)](https://arxiv.org/pdf/1910.07752v1#page=13) uses the scaled sign polynomial and positive measure. Historical credit for the precursor follows these authors. [Hirschman's metadata](https://doi.org/10.1090/S0002-9939-1950-0032705-7) were checked separately. No proof step depends on the 1950 article. |
| 8. Koide | [Version 3, 14 November 2026](https://zenodo.org/records/24215560), Theorems 1.3 and 4.1, pp. 2 and 6. The quantitative bound concerns the Riemann–Jacobi kernel. The one-step zero identity is more general. The classification here uses a different argument. |
| 12. Zacharovas | [Corollary 2](https://arxiv.org/pdf/1605.04018v1#page=2) gives analytic continuation to a strip. Analyticity implies local isolation of zeros. We allow infinitely many changes on the whole line. |

### Proof checks

1. **Lemma 2.** Integrating from the endpoints fixes the two tail signs whenever the sign count is finite. Even-multiplicity zeros are omitted. A change at zero still supplies a factor in the real-variable polynomial even when the reciprocal polynomial loses degree. The transform on the imaginary axis and the formal moment series are used separately. The first surviving moment has mass one before multiplication by the sign polynomial at minimal count.
2. **Theorem 3.** The low-degree remainder in (3) is retained. The real part has a derivative of fixed strict sign as a function of squared frequency, which bounds the continuous argument on a common interval. Normalization by the large-root product permits escaping roots. The value at the imaginary unit keeps the limit nonzero. Positivity and Jensen's inequality exclude nonzero limiting higher moments because the limiting product is entire. Removing the finite zero multiset with multiplicities leaves a quadratic exponential by a Fourier coefficient bound. Decay on the imaginary axis forces positive variance. Differentiating the resulting polynomial times a Gaussian proves the converse and fixes the eventual degree.
3. **Proposition 5.** The matrix square root exists even at the singular endpoint of integration. No inverse of that square root is used. Finite support passes to arbitrary measures by truncation, grid approximation and convergence of every required moment.
4. **Section 5.** The [verifier](../scripts/check_paper2.py) compared all 111 coefficients with the earlier scripts and recomputed each interval from the manuscript tables. The tests for 2, 3, 5 and 7 are strictly negative. Grouping handles 4 and 6. The shifted degree-eight test has eight strictly negative coefficient bounds and zero leading coefficient, covering every integer from 8 onward. The degree-44 test uses moments through order 90 and gives the interval from −67,275,493 to −67,275,492. See [exact outputs](../results/paper2.txt).
5. **Separate arithmetic checks.** The [second implementation](../scripts/check_paper2_cross.py) uses adjacent Euler–Maclaurin truncations to check all 89 zeta enclosures and evaluates the original beta recurrence through degree 90 modulo three primes. Modular agreement is a diagnostic. The proof uses the coefficient identity and rational intervals. The classification and divergence argument use neither computation nor paper 1.

The first exceptional derivative order, a quantitative divergence rate, unimodality and factorization into distinct nondegenerate laws remain unresolved in these papers.

## References shared by both papers

| Paper 1 / Paper 2 | Source and check |
|---|---|
| 4 / 5 | [Hoare, 1962](https://academic.oup.com/comjnl/article-abstract/5/1/10/395338), historical algorithm reference. Both papers specify the randomized model and cost convention explicitly. |
| 7 / 10 | [Régnier, Theorem 1, printed p. 338](https://www.numdam.org/item/ITA_1989__23_3_335_0.pdf#page=5), centered search-tree path lengths. Counting ancestors identifies internal path length with comparisons. Changing the denominator from n plus one to n preserves the limit. |
| 8 / 11 | [Rösler, Theorems 2.1, 3.1 and 4.2](https://www.numdam.org/item/ITA_1991__25_1_85_0.pdf#page=8), printed pp. 91, 92 and 97, for the fixed point, convergence and all real exponential moments. |
| 3 / 2 | [Fill and Janson, before (1.1)](https://arxiv.org/pdf/math/0005235v1#page=2) for the mean and comparison model. [Theorems 3.1, 4.1 and Corollary 4.2](https://arxiv.org/pdf/math/0005235v1#page=10) give Schwartz regularity, the pointwise density equation and strict positivity. |
| 5 / 7 | [Janson, Theorem 1.1(i), (1.10)](https://arxiv.org/pdf/1508.07230v2#page=2) supplies the published upper bound. Section 3 gives the fixed-tolerance lower-bound argument. The predictions in (1.6) are distinguished from proved estimates. |

## Related work search

On 8 December 2026, fresh Hexagon searches for [Quicksort](https://hexagonmath.org/search?q=quicksort), [sign-change excess](https://hexagonmath.org/search?q=sign-change+excess) and [convolution roots](https://hexagonmath.org/search?q=convolution+roots) each returned zero catalog matches. Searches of arXiv and citing records also covered bell shape, polynomial multiples of Gaussians and the Quicksort tails. The Koide preprint above is an example of relevant work outside a Quicksort title search. These searches can miss results embedded in other papers.

## Packaging and metadata checks

The 20 bibliography entries represent 15 distinct entries across the two papers. The second Fill–Hung entry also links the separate extended abstract. DOI metadata were checked against Crossref and DataCite, alongside the linked preprints, slides and original scans. We checked all seven arXiv identifiers with their version suffixes. Where a source is used only for historical context, the tables describe the extent of the check.

Each ZIP was unpacked and compiled from its sole source file three times using pdfLaTeX with shell escape disabled. Both ten-page PDFs passed the [build checks](../papers/build.py) and visual page inspection. The 12 and 16 distinct external link targets in the respective PDFs agree with the sources. Repeating the build on the same installation produced byte-identical ZIPs and PDFs. These tests do not establish mathematical correctness or guarantee moderation.
