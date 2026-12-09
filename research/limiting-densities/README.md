# Limiting densities

* [Quickselect](quickselect/) gives an independent Dickman factor and the sharp uniform density bound exp(−γ). The [derivative jump](quickselect/nonmedian-corner.md) rules out log-concavity at every interior target except the median.
* [Median-of-three Quicksort](median-of-three/beta2-global-proof.pdf) extends the [earlier compact result](../../notes/beta2.md) to global strict log-concavity in the Beta(2,2) case. The [replay instructions](median-of-three/beta2_work/README.md) cover all finite inputs and generation of fresh moments.
* [Dual-pivot Quicksort](dual-pivot/) gives probability-tail estimates for Yaroslavskiy’s algorithm. The global density shape remains open.
* [First-pivot mixtures](first-pivot-mixture.md) treats ordinary Quicksort under conditioning at its first split. The [rank criterion](../../notes/conjecture-review.md#which-sampled-ranks-reproduce-ordinary-quicksort) identifies all first-pivot sampling mixtures with the ordinary limiting law.

These are December 2026 research drafts. Analytic arguments and computer-assisted steps require independent review.

The [earlier left-tail package](median-of-three/beta2-left-tail-certificate/README.md) preserves its original driver and recorded output. The [dual-pivot manuscript](dual-pivot/dual-pivot-tail-results.md) accompanies the PDF and executable checks.

The [Quickselect checker](quickselect/verify_marking.py) tests the two change-of-variable Jacobians and the finite XOR marking bijection used to isolate the independent Dickman process. The passage to every quantile and the sharp density bound use the manuscript’s analytic proof.
