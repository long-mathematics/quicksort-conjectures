# Median-of-three Quicksort: certified left half-line

8 December 2026. This package proves strict negative logarithmic density curvature on `(-infinity, 87/8]`. It does not claim global log-concavity.

Read `beta2_left_tail.md` for the complete argument and `bl_continuation_audit.md` for the endpoint regularization. The new tail theorem gives negativity below `Kprime(-128)`, and the exact enclosure `-1.123648924878459766... > -5/4` overlaps the independently rerun compact certificate.

## Reproduce

Use Python 3 with assertions enabled and install `requirements.txt`. Run:

```
python run_beta2_left.py
python check_beta2_compact.py
```

The complete successful outputs are `beta2_left_output.txt` and `compact_certificate.log`. The first command checks the transform comparisons, 94 complete interval strips, Fourier continuation, Gaussian integral margins, and spatial overlap. The second is the original compact verifier.

The expensive certified moment coefficients are included as derived data. Remove `moments1000.pickle` and `moments2500.pickle` to regenerate them from the recurrence. The 2500-coefficient computation took about 29 minutes in this run; subsequent full tail verification took about 53 seconds with the other derived caches present. All missing disk and grid caches are regenerated automatically.

## Provenance

The moment recurrence and compact verifier come from `long-mathematics/quicksort-conjectures`, commit `2353e8a6e41417c44eef77fc1f7422348e9d5c78`. The local moment module adds configurable precision and progress reporting. The negative-tilt continuation, finite constants, disk comparisons, and interval verification are the new work in this package.

Repository: https://github.com/long-mathematics/quicksort-conjectures

The remaining interval `(87/8, infinity)` is a separate right-tail problem.
