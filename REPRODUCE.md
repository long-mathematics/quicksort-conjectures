# Reproducing the checks

The [shape proof verifier](papers/shape/REPRODUCE.txt) runs separately with FLINT, GMP and python-flint. Use the command `bash papers/shape/verify/run.sh` from the repository root.

The [beta-split counterexample](notes/beta-shape.md) uses only Python and `python-flint==0.9.0`. Run `python3 scripts/check_beta_shape.py` and compare with the [recorded output](results/beta-shape.txt). This standalone check does not require the full shape verifier.

The following checks use the same Python dependency. The two beta windows, transition, root response, continuum and Beta(2,2) checks use multiprocessing with `fork`. All of these except Beta(2,2) use the moment recurrence in `scripts/check_beta_matrix.py`. Both windows and the root response check share the transition frequency solver. The root response calculation uses bounds from both the window and transition checks, then regenerates the samples with additional spatial centers. Use fewer workers if memory is limited. The recorded outputs include diagnostics. The interval comparisons in each script decide success.

| Run from the repository root | Mathematical argument | Output |
|---|---|---|
| `python3 scripts/check_beta_window.py --jobs 32` | [Wider spatial interval from 12 through the transition](notes/beta-window.md) | [Curvature, mass and score bounds](results/beta-window.txt) for the [Gaussian window](notes/gaussian-window.md) and [entropy ranks](notes/rank-window.md) |
| `python3 scripts/check_beta_transition.py --jobs 26` | [Local beta threshold and failure up to 12.75](notes/beta-transition.md) | [Interval tests](results/beta-transition.txt) including the [singularity coefficient](notes/transition-singularities.md) |
| `python3 scripts/check_critical_window.py --jobs 26` | [Extended critical window](notes/critical-window.md) and [left contact scores](notes/left-contact.md) | [Mass, curvature, score and tilt bounds](results/critical-window.txt) |
| `python3 scripts/check_critical_left.py --jobs 8` | [Strict log curvature on the entire left](notes/critical-left-inversion.md) | [Continuous tilt strips and inversion margin](results/critical-left-inversion.txt) |
| `python3 scripts/check_critical_right_finite.py --jobs 8` | [Finite positive tilts](notes/critical-right-finite.md) and the [omitted Fourier tail](notes/tilted-fourier-tail.md) | [Spatial intervals and signed inversion bounds](results/critical-right-finite.txt) |
| `python3 scripts/check_critical_saddle.py --jobs 12` | [Initial complex transform comparison and pointwise curvature on the final interval](notes/critical-saddle.md) | [Seed, exterior Fourier integral and signed margin](results/critical-saddle.txt) |
| `python3 scripts/check_critical_saddle_residual.py --jobs 12` | [Propagating the enclosure to tilt 235](notes/critical-saddle-residual.md) | [Complex residual on 76 disks](results/critical-saddle-residual.txt) |
| `python3 scripts/check_critical_contour_remainders.py` | [Remainders for the deformed split contour](notes/critical-contour-remainders.md) | [Endpoint, vertical and truncated mean estimates](results/critical-contour-remainders.txt) |
| `python3 scripts/check_asymmetric_beta_band.py --jobs 10` | [Non-log-concave asymmetric parameters at finite concentration](notes/asymmetric-beta-concentration.md) | [Parameter boxes](results/asymmetric-beta-band.txt) |
| `python3 scripts/check_asymmetric_beta_limit.py` | [Spatial witness for concentrated asymmetric laws](notes/asymmetric-beta-concentration.md) | [Signed inversion for the limiting witness](results/asymmetric-beta-limit.txt) |
| `python3 scripts/check_right_inversion.py` | [Far-right tilted inversion](notes/right-inversion.md) | [Envelope and inversion margins](results/right-inversion.txt) |
| `python3 scripts/check_right_mean.py` | [Mean under positive tilts and possible Gaussian contacts](notes/right-mean.md) | [Mean enclosure and Gaussian positions](results/right-mean.txt) |
| `python3 scripts/check_early_right.py` | [Right inversion from tilt 235](notes/early-right.md) | [Integrated Fourier errors](results/early-right.txt) |
| `python3 scripts/check_beta_right_cutoff.py` | [Explicit right cutoff](notes/beta-right-cutoff.md) | [Scalar checks for the analytic estimates](results/beta-right-cutoff.txt) |
| `python3 scripts/check_root_response.py --jobs 32` | [Separate root and descendant parameters](notes/root-response.md) | [Root derivative, transition slope and variance decomposition](results/root-response.txt) for the [response of the full tree](notes/split-response.md) |
| `python3 scripts/check_beta_split_order.py` | [Convolution comparisons across split parameters](notes/beta-split-order.md) | [Fourteenth-moment enclosures in both normalizations](results/beta-split-order.txt) |
| `python3 scripts/check_beta_zero_window.py` | [Strict curvature near parameter zero](notes/beta-zero-window.md) | [Fourier bounds, curvature, mass and endpoint scores](results/beta-zero-window.txt) |
| `python3 scripts/check_beta_continuum.py --jobs 20` | [All real beta parameters from 12.75 through 35](notes/beta-continuum.md) | [Polynomial tests](results/beta-continuum.txt) |
| `python3 scripts/check_beta2.py` | [Highest point and compact curvature at 2](notes/beta2.md) | [Inversion check](results/beta2.txt) |
| [Integrated median-of-three replay command](research/limiting-densities/median-of-three/beta2_work/README.md) | [Strict log curvature on the entire line at 2](research/limiting-densities/median-of-three/beta2-global-proof.pdf) | [Integrated replay](research/limiting-densities/median-of-three/beta2_work/beta2_global_output.txt) |
| `python3 scripts/check_beta_one_to_two.py` | [Uniform degree-12 score test from 1 to 2](notes/beta-one-to-two.md) | [Positive definite matrices on all 32 parameter panels](results/beta-one-to-two.txt) |
| `python3 scripts/check_beta_matrix.py` | [Integer beta parameters 13 through 35](notes/beta-matrix.md) | [23 witnesses](results/beta-matrix.txt) |
| `python3 scripts/check_beta_range.py` | [All real beta parameters at least 35](notes/beta-range.md) | [Subdivision check](results/beta-range.txt) |
| `python3 scripts/check_picard_seed.py` | [Independent transform enclosure on the disk of radius 1/4](notes/picard-seed.md) | [Error budget](results/picard-seed.txt) |

To regenerate the illustration in the [local threshold note](notes/beta-transition.md), run `python3 scripts/plot_beta_transition.py --jobs 26` with Inkscape installed. This recomputes the 104 samples and writes [SVG](output/figures/beta-transition.svg) and [PNG](output/figures/beta-transition.png).

From the repository root, use Python 3.10 or later with assertions enabled. The basic suite needs only the Python standard library, a POSIX shell and diff.

```sh
./check.sh
```

The script creates a temporary directory, runs the original eighteen programs below and the separate [paper 2 manuscript checks](papers/README.md#reproduction) and compares their output with the saved text files. It does not fetch data or change the checkout.

| Program | Scope of the check |
|---|---|
| [Cumulant](scripts/check_cumulant.py) | Rational beta-integral recursion and a strict interval for the 12th cumulant using a bound on the zeta tail. [Output](results/cumulant.txt) |
| [Right-tail kernel](scripts/check_kernel.py) | Exact polynomial identity after clearing denominators. The 180 rational grid evaluations check the averaged first-order coefficient, leaving the analytic remainder estimates to the proof. [Output](results/kernel.txt) |
| [Multi-pivot root](code/certify_multipivot.py) | Gaussian integer coefficient comparisons for Rouché's theorem at 64 pivots. [Output](results/multipivot.txt) |
| [Terminal-list thresholds](code/check_leaf_thresholds.py) | Integer modulus and argument tests for the first pivot counts 7, 13, 26 and 57. [Output](results/leaf-thresholds.txt) |
| [Symbol variance](code/symbol_variance.py) | Rational enclosure of the proposed series, including the omitted terms estimated in the note. [Output](results/symbol-variance.txt) |
| [Adaptive sort](code/adaptive_check.py) | Exhaustive counting inequalities and comparison of two traversal traces for every permutation of sizes 1 through 8 and four pivot policies. The stable partition is simulated. [Output](results/adaptive-check.txt) |
| [Equal keys](code/equal_keys_check.py) | Exact enumeration of all ordered multiset words through size seven. Checks both children jointly, mean scans and the sign and size of the input-model difference for $`k=1`$. [Output](results/equal-keys.txt) |
| [Limited independence](code/limited_independence_check.py) | Exhaustive schedules with cleanup through size five, quadratic draws over a field of size 11, and integer tests of the affine construction. [Output](results/limited-independence.txt) |
| [Transport](code/transport_check.py) | Exact laws through size 64 and quantile matching at pairs of sizes. The final roots and logarithmic scales are rounded. [Output](results/transport.txt) |
| [Right-tail mass](scripts/audit_right_tail_mass.py) | Decimal quadrature of the unexpanded kernel with a centered two-point partner. This is a numerical regression for the coefficient, with no claim of interval certification or integration of the actual Quicksort density. [Output](results/right-tail-mass.txt) |
| [Convolution roots](scripts/check_roots.py) | A second rational cumulant recurrence and integer interval bounds on square expectations through moment 40. [Output](results/roots.txt) |
| [Nested covariance](code/symbol_integral_check.py) | Floating-point integration of the unsplit covariance equation at two meshes. The rational variance program supplies the separate enclosure. [Output](results/symbol-integral-check.txt) |
| [Base sorters and finite tails](code/variant_checks.py) | Two exact methods for the first two leaf-count moments, four size-63 base costs and discrete extrapolation tests. [Output](results/variant-checks.txt) |
| [Adaptive and noise checks](code/adaptive_noise_audit.py) | Exact small-tree coupling and comparison witnesses under bounded-density noise. [Output](results/adaptive-noise-audit.txt) |
| [Noise bands](scripts/check_bands.py) | Dynamic programming over every permitted split with zero, one or two exposed sides through size 512, for ten rank bounds. [Output](results/bands.txt) |
| [Derivative signs](scripts/check_signs.py) | An exact interval test through moment 90 for a degree-44 polynomial. The proof connecting the negative interval to sign changes is in the [note](notes/sign-changes.md). [Output](results/signs.txt) |
| [Pivot rules](code/pivot_progress_check.py) | Exhaustive small path and marginal checks, root bounds, coefficient estimates and beta identities for the specified sorter. [Output](results/pivot-progress.txt) |
| [Noise comparison](code/noise_domination.py) | Sorting and selection inequalities for all permutations and target ranks through size eight, including the one-sided greedy bound, its failure when the side can switch, and the [maximum-selection lower bound](notes/noise-find.md#9-a-fixed-target-already-attains-the-worst-order) for every feasible pair of equal-length arms. [Output](results/noise-domination.txt) |
| [Symbol residual](code/symbol_residual_check.py) | Frozen-tree identities, record distributions and independence of two restricted depths on seven points. [Output](results/symbol-residual.txt) |

## Pointwise log curvature for symmetric beta splits

With Python and `python-flint==0.9.0` on a system supporting `fork`, run the following from the repository root. Use an ordinary Python invocation with assertions enabled. The worker count can be reduced to limit memory usage.

```sh
python3 scripts/check_beta_interior_window.py --jobs 8
```

The command reconstructs the dyadic trial, checks the split residual and its initial band, verifies the Fourier tails, and bounds curvature, endpoint derivatives and mass over all real parameters from 1 to 2. [Proof](notes/beta-interior-window.md) · [Expected output](results/beta-interior-window.txt)

## Optional comparison of cumulant recurrences

The fast square test verifies the earlier degree-12 value internally. To compare all rational parts through degree 40 with the slower original bivariate expansion, run the following from the repository root. This comparison checks the algebra shared by the two certificates. It does not require a numerical zeta library.

```sh
PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=scripts python3 - <<'PY'
from check_cumulant import rational_cumulants
from check_roots import parts
assert rational_cumulants(40) == parts(40)
print("Both recurrences agree through order 40.")
PY
```

## Optional numerical experiments

With NumPy and SciPy installed, run the following command. The recorded run used NumPy 2.3.5 and SciPy 1.16.3.

```sh
OPENBLAS_NUM_THREADS=1 python3 code/shape.py
```

The [floating-point output](results/shape.txt) is for comparison only. It also evaluates the exact finite-size probability-generating recurrence in floating point, at frequency one in the normalization of [the rates note](notes/rates.md). The proposed scaled error moves toward the predicted complex value slowly. The finite-size evidence cannot certify an asymptotic constant.

The [derivative experiment](code/shape_orders.py) runs the same Fourier iteration at two resolutions and counts sampled sign changes for orders one through eight. Its [saved values](results/shape-orders.txt) have no interval error bounds.

For the suite plus both optional experiments, run `./check.sh --numeric`. Last-place differences in the numerical experiment can depend on the numerical libraries. None of these checks constitutes formal verification of a whole proof.

## Optional live GitHub math check

The [browser check](scripts/check_github_math.py) compares this checkout with the public pages on the main branch. Run it after pushing, from a checkout matching that branch. It requires network access, Python Playwright and Chromium. Use a virtual environment if desired.

```sh
python -m pip install playwright
python -m playwright install chromium
python scripts/check_github_math.py
```

To use an installed Chrome instead of downloading Chromium, set the environment variable `CHROME_BIN` to its executable path. The script reads every tracked Markdown file and checks the number, order and LaTeX of the rendered MathML elements after normalizing whitespace. It also checks for error messages and unparsed dollar signs. It depends on GitHub's current HTML structure. It cannot judge mathematical correctness or detect every visual layout issue.

Use GitHub's backtick-protected inline syntax and fenced math blocks. Keep spaces around less-than signs before letters in displays. The original website silently changed some norms to absolute values and some thin spaces to commas. It also rejected the operator-name macro. The live check catches changes that a local LaTeX syntax check can miss.

## README figure

Run `python3 scripts/plot_density.py` from the repository root with the [Paper 4 verifier dependencies](papers/shape/REPRODUCE.txt), NumPy and Inkscape installed. The [plotting script](scripts/plot_density.py) regenerates the frequency panels in a temporary directory and writes the [SVG](output/figures/quicksort-density.svg) and [PNG](output/figures/quicksort-density.png). It uses Lato when available.

The curve is a numerical Fourier inversion of the limiting characteristic function. The percentages estimate the full tail probabilities, including the portions beyond the plotted range. The script evaluates the distribution function by Gil-Pelaez inversion at −1 and +1 using the same quadrature nodes. The final plotting calculations use double precision and are separate from the interval proofs in [Section 6](output/pdf/quicksort-shape.pdf#page=13).
