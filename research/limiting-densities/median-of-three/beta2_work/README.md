# Beta(2,2) global log-concavity certificate

This package contains the analytic proof and interval-arithmetic certificates
for global strict log-concavity of the centered Beta(2,2) entropy fixed point,
including its interpretation as the median-of-three Quicksort path-length
limit. Start with `beta2_global_log_concavity.md` for the theorem and the four
overlapping ranges of the proof. The arguments and arithmetic certificates
have been internally checked; this is a new computer-assisted research
proof for independent mathematical review.

## Requirements

Use Python 3 on Linux with assertions enabled and `python-flint==0.9.0`.
The recorded environment used Python 3.12.16 and FLINT 3.6.0. No numerical
packages other than python-flint are required. The original compact verifier
uses a Linux `fork` multiprocessing context. Do not run with `python -O`.

Keep `beta2_work` and `beta2_right_work` as sibling directories. Their parent
may have any name, and the package may be moved to any absolute location.
The code does not access the original Git checkout or a fixed dependency
installation path.

```bash
cd beta2_work
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 -u run_beta2_global.py
```

The final success line is:

```text
ALL FINITE INPUTS FOR GLOBAL STRICT BETA2 LOG-CONCAVITY PASSED
```

The driver writes its complete transcript to `beta2_global_output.txt`.
The supplied transcript records an earlier successful complete run; copy it
elsewhere before rerunning if you want to preserve that particular file.
The left and positive finite subdrivers also write separate transcripts.
The analytic arguments connecting these strict interval comparisons into
a global theorem are in the accompanying notes; the program is not a
formal proof-assistant verification of those arguments.

## Regeneration options

The minimal archive contains two caches of rigorously enclosed Taylor
coefficients: `moments1000.pickle` and `moments2500.pickle`. It contains no
derived disk-transform or complex-grid caches. Their first use therefore
reconstructs all those transforms and grids directly from the supplied
moment enclosures. The driver checks the two supplied files against the
SHA-256 hashes in `moment_cache_manifest.json`.

To retain those moment enclosures but regenerate all derived transforms,
finite complex grids and positive real grids, run:

```bash
python3 -u run_beta2_global.py --rebuild-transforms
```

To independently recompute the moment enclosures from the original
recurrence, and then regenerate every derived table and rerun all numerical
assertions, run:

```bash
python3 -u run_beta2_global.py --fresh
```

`--fresh` removes only the named generated data files before recalculating
them. Successful moment generation records local hashes in
`moment_cache_local_manifest.json`; later runs also accept those hashes.
A hash confirms file identity, while the `--fresh` recurrence supplies the
independent mathematical reconstruction. All interval endpoint information
is retained during serialization and reloading.

Either policy can be inspected without computation or file changes:

```bash
python3 run_beta2_global.py --fresh --show-plan
python3 run_beta2_global.py --rebuild-transforms --show-plan
```

The 2,500-term moment recurrence took 1756.76 seconds (about 29 minutes) in
the recorded environment. The supplied integrated transcript took 219.85
seconds with the existing moment, disk and positive-grid caches available
at launch; the left complex grid and positive real grids are recomputed on
each run. A first run from the minimal archive also generates all omitted
transform caches and complex grids, and consequently takes longer. Runtime
and parallel-process performance depend on the machine.

## Proof organization

- `beta2_global_log_concavity.md`: statement, normalization, exact interval
  overlaps, and implications for the already isolated mode.
- `beta2_left_tail.md`: negative-tilt MGF comparisons, convexity continuation,
  stopped split-tree argument, and Fourier inversion margin.
- `notes/beta2.md`: original compact theorem and mode enclosure.
- `beta2_positive_finite.md`: positive finite rectangles, Wronskian seeds,
  and 144 fixed-tilt inversion intervals.
- `beta2_right_tail_wronskian.md`: analytic continuation from tilt 13 to
  infinity and its second-derivative inversion test.
- `../beta2_right_work/high_frequency.md`: deformed-contour high-frequency
  bounds used by both positive-tilt pieces.
- `bl_continuation_audit.md`: independent internal audit of the left
  convolution-curvature step, including endpoint regularization.

`certificate_files.json` gives the exact minimal package file list, grouped
by source, proof, cache, and reference output. `SOURCE_PROVENANCE.md`
identifies the original source commit and its included dependencies.
Historical archived notes retain their original open-problem statements;
the new global theorem supersedes the Beta(2,2) log-concavity status there.
