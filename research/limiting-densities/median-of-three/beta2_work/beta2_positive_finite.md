# Finite positive-tilt certificates for Beta(2,2)

All assertions in this note passed with outward Arb/Acb arithmetic on
8 December 2026. These are the finite inputs to the high-frequency and
Wronskian continuation arguments, rather than a substitute for those analytic
arguments. The recorded output is `beta2_positive_output.txt`.

Write \(M(z)=\mathbb E e^{zX}\), \(K=\log M\) on the real line,
\(\beta=12/7\), and

\[
 C(t,y)=M(t+iy)/M(t),\quad D(t,y)=\partial_t C(t,y),\quad
 h(y)=(1+y^2/160)^{-5},\quad d_0(t)=.0005e^{7-t}.
\]

All terminating decimals below denote rational numbers. The finite routines
use the same interval moment recurrence and analytic disk continuation as the
left-tail proof. `run_beta2_positive.py` runs every check in this note.

## 1. Two positive transform disks

The positive comparison verifier gives

\[
 K(1)<.07324,\qquad K(9)<45.140,\qquad K(14)<555.763.
\]

In particular \(M(1)<1.2\). The sharper negative comparison from the
left-tail proof gives
\(K(-s)\le .273s\log s-.36s\) for \(s\ge16\). Convexity then proves
the following bounds on the disks with the indicated real diameters:

| Real diameter | Function | Absolute bound |
|---|---|---|
| \([-8192,9]\) | \(e^{2.1z}M(z)\) | \(e^{64.05}\) |
| \([-512,14]\) | \(e^{.25z}M(z)\) | \(e^{560}\) |

`right_disk_bounds.py` checks the endpoint inequalities. The 2,500 exact
interval Taylor coefficients are transformed to disk coefficients by the
Möbius substitution described in `beta2_left_tail.md`. The remainder is the
geometric Cauchy bound for that disk. The first disk is used for the finite
strips below 7 and for the extended high-frequency seed on \([7,8]\); the
second is used on \([7,13]\).

The disk polynomial is evaluated using Arb's real-polynomial/complex-argument
routine, with outward rounding of the input coefficients. Generic complex
Horner evaluation causes severe interval wrapping at some of these points;
the stable evaluator retains the same mathematically valid enclosures while
avoiding that loss of precision. No interval uncertainty is discarded.

## 2. Common interpolation and its remainder

`positive_grid.py` generates 204 real strips. The widths are \(1/4\) on
\([0,3]\), \(1/8\) on \([3,5]\), \(1/16\) on \([5,10]\), and
\(1/32\) on \([10,13]\). Each strip has center \(t_0\) and width \(h\).
A finite dyadic number \(m_0\), obtained from a rigorous derivative enclosure,
centers the phase; its exact value is immaterial to the validity of the
construction.

For each frequency center \(jh\), interpolate

\[
 U_j(w)=\frac{e^{-m_0h(w+ij)}M(t_0+h(w+ij))}{M(t_0)}
\]

at \(w=ik/8\), \(-8\le k\le8\), by a polynomial of degree at most 16.
The denominator is a strictly positive real interval. An upper bound on the
radius-five circle is supplied by

\[
 A=\frac{M(t_0-5h)e^{5m_0h}+M(t_0+5h)e^{-5m_0h}}{M(t_0)}<10.
\]

This is independent of the frequency center. Cauchy's interpolation formula
gives, for \(|w|\le R<5\), the remainder

\[
 e(R)=\frac{AR}{5-R}\prod_{k=1}^{8}
 \frac{R^2+(k/8)^2}{25-(k/8)^2}.
\]

Radius .711 covers the normalized complex cells. Radius .9 and Cauchy circles
of radius .18 bound the first three derivatives of the interpolation error.
These error balls are added to all evaluations and derivatives. Data and
polynomial arithmetic errors are propagated separately by Arb.

For a real normalized coordinate \(a\),

\[
 K'(t_0+ha)=m_0+h^{-1}(\log U_0)'(a),\qquad
 K''(t_0+ha)=h^{-2}(\log U_0)''(a).
\]

Likewise
\(U_j(a+ib)/U_0(a)=e^{-im_0y}C(t_0+ha,y)\),
where \(y=h(j+b)\). Differentiating this ratio at fixed \(y\) gives the
centered phase version of \(D\). Absolute values are unaffected by that
phase. Adaptive subdivision is used only to sharpen these interval
evaluations; success always requires the stated strict interval comparison.

## 3. The finite envelope inputs

The following base-envelope rectangles all passed:

| Tilt interval | Frequency interval |
|---|---|
| \([0,3]\) | \([0,52]\) |
| \([3,4]\) | \([0,40]\) |
| \([4,5]\) | \([0,20]\) |
| \([5,6]\) | \([0,10]\) |
| \([6,7]\) | \([0,5]\) |
| \([7,13]\) | \([0,4]\) |

On their union the asserted bound is \(|C(t,y)|\le h(y)\). At a shared
tilt endpoint the larger-frequency rectangle is supplied by the preceding
strip. At zero frequency the verifier checks
\(\Re K''(t+iy)>1/16\) throughout the first frequency cell. Integrating
twice in the imaginary direction gives
\(|C(t,y)|\le e^{-y^2/32}\le h(y)\) there.

The same finite interpolation checks give

\[
 |C(t,y)|\le d_0(t)h(y)
\]

on the portions with \(t\in[6,13]\), \(y\ge3.5\), and with
\(t\in[12,13]\), \(y\ge1.75\), inside the rectangles in the table.

An additional 16 strips, generated with the first disk above, extend the
first of these bounds to

\[
 7\le t\le8,\qquad 3.5\le y\le25.
\tag{1}
\]

All 16 assertions passed in `positive_D_seed.py`. Together with the four
bounded contour-majorant iterations in `../beta2_right_work/high_frequency.py`,
(1) supplies the global high-frequency seed for \(7\le t\le8\).

The separate high-frequency argument uses the table's base-envelope checks
to establish \(|C|\le h\) at all omitted frequencies. It then continues the
stronger envelope to \(t\ge8\), and lowers its frequency threshold to
\(7/4\) for \(t\ge13\). That continuation is proved and checked in the
companion high-frequency note and scalar scripts.

## 4. Finite inputs for the right-tail Wronskian argument

Set

\[
 F(v)=v^{1+\beta v}M(v),\quad
 \lambda(t)=\sqrt{12}\,e^{t/2}/t,
\]

\[
 d'(z)=3/z+\beta(\log z+1)-1,\qquad
 l(t)=K'(t)+d'(t).
\]

The real assertions checked by `positive_cert.py` are

\[
 F'(v)<4,\quad |F''(v)|<12\quad(.1\le v\le1),
\]

\[
 l(t)<1.05\lambda(t),\qquad K''(t)<.6\lambda(t)
 \quad(1\le t\le13).
\tag{2}
\]

The small-child derivatives are evaluated directly from the transform and
its first two logarithmic derivatives:

\[
 J(v)=1/v+\beta(\log v+1)+K'(v),\quad
 F'=FJ,\quad F''=F[J^2-1/v^2+\beta/v+K''].
\]

For \(q=\sqrt{\lambda(t)}y\), put

\[
 H_0(q)=
 \begin{cases}
 e^{-.16q^2},&0\le q\le6,\\
 e^{-5.76}(6/q)^6,&q\ge6.
 \end{cases}
\]

The finite complex assertions are

\[
 |C(t,y)|\le H_0(q),\qquad
 |D(t,y)|\le .6\lambda(t)yH_0(q)
 \quad(12\le t\le13,\ 0\le y\le7/4).
\tag{3}
\]

At frequency zero the verifier checks
\(\Re K''(t+iy)>.32\lambda(t)\) and
\(|K''(t+iy)|<.59\lambda(t)\) on the first cell. Integrating in the
imaginary direction gives both assertions in (3), with strict margins in
the continuous ratios at zero.

Finally set

\[
 \sigma(t,y)=e^{iy/2}\frac{t}{t+iy},\qquad
 \delta(t,y)=d'(t+iy)-d'(t),
\]

\[
 E(t,y)=D(t,y)-l(t)(\sigma(t,y)-1)C(t,y)+\delta(t,y)C(t,y).
\]

The last finite check is

\[
 |E(13,y)|\le .04\lambda(13)yH_0(\sqrt{\lambda(13)}y)
 \quad(0\le y\le7/4).
\tag{4}
\]

To avoid cancellation at zero, differentiate the bracket in
\(E/C=K'(t+iy)-K'(t)-l(t)(\sigma-1)+\delta\).
After division by \(i\), its derivative in \(y\) is

\[
 K''(t+iy)-l(t)\sigma(t,y)\left(\frac12-\frac1{t+iy}\right)
 +d''(t+iy).
\]

Its modulus is certified below \(.04\lambda(13)\) on the first frequency
cell at \(t=13\). Together with (3) this proves (4) there. Elsewhere the
original expression for \(E\) is checked directly. All assertions
(2)--(4) passed. These are exactly S1--S4 in
`beta2_right_tail_wronskian.md`, with \(M(1)<1.2\) supplied by Section 1.

## 5. Fixed-tilt inversion on the remaining compact interval

For each of the 144 real strips in \([7,13]\), fix its center \(t_0\)
and let \(x\) range over
\([K'(t_0-h/2),K'(t_0+h/2)]\). The tilt remains fixed as \(x\) varies.
Use the interpolation polynomials to integrate

\[
 \Re\int_0^{3.5}y^2e^{-ixy}C(t_0,y)\,dy.
\]

On each frequency cell expand the remaining phase around the cell center
through degree nine and integrate the resulting polynomial exactly. Its
remainder is bounded by
\(2(|x-m_0|h/2)^{10}/10!\); the code also checks
\(|x-m_0|h<1\). Add the interpolation remainder multiplied by the cell
length and largest \(y^2\) on the cell. Uncertainty in the whole interval
of \(x\) is retained in every coefficient.

The high-frequency continuation supplies the omitted absolute integral

\[
 d_0(t_0)\int_{3.5}^\infty y^2(1+y^2/160)^{-5}\,dy.
\]

The latter integral is computed by the usual integration-by-parts recurrence
for \(\int(1+w^2)^{-k}dw\). All 144 finite comparisons passed, with smallest
displayed difference between the truncated lower bound and this tail bound
greater than \(0.00174451968622\).

The mean endpoints were separately enclosed:

\[
\begin{aligned}
 K'(7)&=8.6733617284443566285879042813783572\ldots<87/8,\\
 K'(13)&=164.4052723123619065892288165728377395\ldots.
\end{aligned}
\]

Thus these strips overlap the existing compact interval and meet the analytic
right-tail theorem exactly at \(K'(13)\). With the global high-frequency
envelope proved separately, fixed-tilt inversion establishes strict negative
logarithmic curvature throughout \([K'(7),K'(13)]\).

## Run records

`run_beta2_positive.py` verifies the positive disk comparisons, all 204 primary
strips, the 16 extra high-frequency seed strips, the 144 inversion inequalities,
and the endpoint overlaps. The main positive grid was first generated in
364.97 seconds and the extra seed in 40.81 seconds. Cached-data verification
of the finite inequalities takes about ten seconds. The integrated driver
`run_beta2_global.py` also invokes the left-tail, original compact,
Wronskian-scalar and high-frequency verifiers.

