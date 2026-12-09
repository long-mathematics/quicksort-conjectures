# Dual-pivot Quicksort research calculations

This directory concerns the centered limiting comparison count of
Yaroslavskiy's dual-pivot Quicksort, with Dirichlet(1,1,1) split weights.

## Mathematical status

**Proved in the accompanying notes:**

* All real exponential moments.
* A unique interior minimizer of the variational ratio \(q/H\).
* The left-tail estimates
  \[
  \log \mathbb E e^{-sX}=c_*s\log s+O(s),\qquad
  \log[-\log\mathbb P(X\le-x)]=x/c_*+O(1),
  \]
  with \(c_*=19/10-\min q/H\).
* The right-tail estimate
  \[
  -\log\mathbb P(X\ge x)
  =x\log x+x\log\log x+O(x).
  \]
* A conditional continuation of negative-tilt variance bounds from the
  finite range \(0<s\le512\) to the entire positive half-line.

**Certified with Arb:**

* \(1.493095372252<\min q/H<1.493095372253\).
* The rational/logarithmic/exponential arithmetic in the conditional
  variance-continuation argument.

**Not established here:**

* The finite transform premises of the variance-continuation argument.
* Global log-concavity or unimodality.
* Eventual density log-concavity in either tail.
* A differentiated saddle-point expansion or its numerical cutoff.

The floating-point files provide exploratory evidence only.

## Proof notes

* dual-pivot-left-tail.md: complete variational and left-tail proof.
* dual-pivot-right-tail.md: complete two-term logarithmic right-tail proof.
* dual-pivot-variance-continuation.md: analytic implication from explicit
  finite variance premises, which remain unverified by interval arithmetic.

## Certified scripts

The two certificates need Python and python-flint 0.9.0 only. With the
package installed in the active Python environment, run:

    python3 variational_certificate.py
    python3 variance_continuation_constants.py

Both scripts use 160-bit Arb balls and assertions. Do not run Python with
assertions disabled. They require no external data and no absolute paths.
The first ends with

    PASS: 1.493095372252 < h_star < 1.493095372253

The second ends with

    PASS: arithmetic for the conditional continuation lemma

The second script checks numerical constants in an analytic lemma; it
does not check the lemma's transform hypotheses.

## Exploratory programs

These programs use ordinary floating-point arithmetic. No quadrature,
interpolation, iteration, or Fourier-truncation error is enclosed.
The quadrature toll is recentered by its numerical mean, so its discrete
fixed point is also slightly different from the continuous model.

The run used Python packages NumPy 2.3.5 and SciPy 1.17.0, and a C++
compiler with OpenMP. Exact package versions are in requirements.txt.
From this directory:

    python3 make_quadrature.py 48 quad48.txt
    g++ -O3 -fopenmp cf_numeric.cpp -o cf_numeric
    ./cf_numeric quad48.txt 4097 0.02 30 cf48wide.txt 3
    python3 analyze_cf.py cf48wide.txt

The arguments to cf_numeric are: quadrature file, number of frequency
points, frequency spacing, iteration count, output file, thread count.
The frequency cutoff in this example is 81.92.

For negative-tilt derivatives:

    g++ -O3 -fopenmp negative_tilt.cpp -o negative_tilt
    ./negative_tilt quad48.txt 8193 0.0625 35 negative48_512.txt 3

The arguments have the same meanings, with real negative-tilt parameter
in place of frequency. This example reaches \(s=512\). The largest run
uses several gigabytes of memory because interpolation weights are
precomputed for every parameter and quadrature node.

## Recorded exploratory results

The wide Fourier calculation puts the mode near \(-.22\), with height
about .91073. On the sampled points with \(f>10^{-8}\), the smallest
computed \(-(\log f)''\) is about .12645. At zero the computed curvature
is about 3.64301.

The negative-tilt run gives \(sK_-''(s)\) about .399225 at 64,
.403031 at 128, .404963 at 256 and .405908 at 512. The numerical
variance-continuation margins are positive throughout the sampled range.

Apparent curvature signs where the inverted density is close to the
floating-point error level are unreliable. Earlier apparent negatives
disappeared when the Fourier cutoff was doubled; they are not
counterexamples.

## Suggested package contents

For the proof package include the three mathematical notes, this README,
the two certificate scripts and requirements.txt.

If the exploratory calculation is included, also include cf_numeric.cpp,
negative_tilt.cpp, make_quadrature.py and analyze_cf.py. The data files can
be reproduced with the commands above; compiled executables are optional
and platform dependent.
