# Source and cache provenance

The original repository is
[long-mathematics/quicksort-conjectures](https://github.com/long-mathematics/quicksort-conjectures).
The read-only baseline used for this work was commit
`2353e8a6e41417c44eef77fc1f7422348e9d5c78`.
No remote repository mutation was performed.

The following baseline files are included unchanged:

| Included path | Fixed-commit original |
|---|---|
| `check_beta2_compact.py` | [scripts/check_beta2.py](https://github.com/long-mathematics/quicksort-conjectures/blob/2353e8a6e41417c44eef77fc1f7422348e9d5c78/scripts/check_beta2.py) |
| `notes/beta2.md` | [notes/beta2.md](https://github.com/long-mathematics/quicksort-conjectures/blob/2353e8a6e41417c44eef77fc1f7422348e9d5c78/notes/beta2.md) |
| `notes/split-shape.md` | [notes/split-shape.md](https://github.com/long-mathematics/quicksort-conjectures/blob/2353e8a6e41417c44eef77fc1f7422348e9d5c78/notes/split-shape.md) |
| `notes/beta-shape.md` | [notes/beta-shape.md](https://github.com/long-mathematics/quicksort-conjectures/blob/2353e8a6e41417c44eef77fc1f7422348e9d5c78/notes/beta-shape.md) |
| `papers/shape/orders.tex` | [papers/shape/orders.tex](https://github.com/long-mathematics/quicksort-conjectures/blob/2353e8a6e41417c44eef77fc1f7422348e9d5c78/papers/shape/orders.tex) |
| `papers/shape/positive.tex` | [papers/shape/positive.tex](https://github.com/long-mathematics/quicksort-conjectures/blob/2353e8a6e41417c44eef77fc1f7422348e9d5c78/papers/shape/positive.tex) |

`orders.tex` inputs `positive.tex`; the latter has no further TeX inputs.
These archived sources provide the general transform/density setup and
original finite compact theorem. Other links inside these notes refer to
the same fixed repository commit. The archived files have deliberately not
been edited to reflect the new global Beta(2,2) result.

The local `scripts/check_beta2.py` has the same moment recurrence as the
baseline. Its only changes are an adjustable working-precision argument
(default 2200 bits) and progress messages every 100 steps. The untouched
`check_beta2_compact.py` is the program executed for the original compact
certificate. All other numerical and proof sources in the minimal file
list are the new work in this package.

The cached moment files store Taylor coefficients of M(z), namely
E[X^n]/n!, as Arb midpoint/radius pairs with exact dyadic encodings. They
were computed using the local recurrence with degree 1000 at 10000-bit
working precision and degree 2500 at 22000-bit working precision. Their
sizes, hashes and measured relative accuracies are recorded in
`moment_cache_manifest.json`. The global driver's `--fresh` option
recalculates them and all derived data from these included sources.

Reference numerical environment: Python 3.12.16, python-flint 0.9.0,
FLINT 3.6.0, Linux. The reference transcript is `beta2_global_output.txt`.
It records the complete integrated assertion pass, including a fresh run
of the original compact verifier; its 219.85-second elapsed time used
existing numerical caches. The later portability changes only add CLI
cache policies, source provenance and moment-cache hash checks. They do
not change the certified numerical inequalities.
