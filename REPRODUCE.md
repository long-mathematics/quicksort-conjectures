# Reproducing the checks

From the repository root, use Python 3.10 or later with assertions enabled. The basic suite needs only the Python standard library, a POSIX shell and diff.

```sh
./check.sh
```

The script creates a temporary directory, runs the five programs below and compares their output with the saved text files. It does not fetch data or change the checkout.

| Program | Scope of the check |
|---|---|
| [Cumulant](scripts/check_cumulant.py) | Rational beta-integral recursion and a strict interval for the 12th cumulant using a bound on the zeta tail. [Output](results/cumulant.txt) |
| [Right-tail kernel](scripts/check_kernel.py) | Exact polynomial identity after clearing denominators. The 180 rational grid evaluations check the averaged first-order coefficient, leaving the analytic remainder estimates to the proof. [Output](results/kernel.txt) |
| [Multi-pivot root](code/certify_multipivot.py) | Gaussian integer coefficient comparisons for Rouché's theorem at 64 pivots. [Output](results/multipivot.txt) |
| [Symbol variance](code/symbol_variance.py) | Rational enclosure of the proposed series, including the omitted terms estimated in the note. [Output](results/symbol-variance.txt) |
| [Adaptive sort](code/adaptive_check.py) | Exhaustive counting inequalities and comparison of two traversal traces for every permutation of sizes 1 through 8 and four pivot policies. The stable partition is simulated. [Output](results/adaptive-check.txt) |

## Optional numerical experiment

With NumPy and SciPy installed, run the following command. The recorded run used NumPy 2.3.5 and SciPy 1.16.3.

```sh
OPENBLAS_NUM_THREADS=1 python3 code/shape.py
```

The [floating-point output](results/shape.txt) is for comparison only. It also evaluates the exact finite-size probability-generating recurrence in floating point, at frequency one in the normalization of [the rates note](notes/rates.md). The proposed scaled error moves toward the predicted complex value slowly. The finite-size evidence cannot certify an asymptotic constant.

For the suite plus the optional experiment, run `./check.sh --numeric`. Last-place differences in the numerical experiment can depend on the numerical libraries. None of these checks constitutes formal verification of a whole proof.
