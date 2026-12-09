# Positive-tilt high frequencies for the Beta(2,2) limit

Research calculation, 8 December 2026. This note supplies the high-frequency
estimates used with the compact and low-frequency certificates. The scalar
certificates are high_kernel_constants.py and high_frequency.py. The finite
complex rectangles are certified separately by positive_cert.py and
positive_D_seed.py in the companion beta2_work directory.

Write \(B=12/7\), \(M(z)=\mathbb Ee^{zX}\), \(K(t)=\log M(t)\), and

\[
F(z)=z^{1+Bz}M(z),\quad
\lambda(t)=\sqrt{12}\,e^{t/2}/t,\quad
C(t,y)=M(t+iy)/M(t).
\]

The desired envelopes are

\[
h(y)=(1+y^2/160)^{-5},\qquad
D(t)=.0005e^{7-t}.
\tag{1}
\]

The combined certificates and argument below establish

\[
\begin{array}{ll}
|C(t,y)|\le h(y),&0\le t\le13,\quad y\ge0,\\[2pt]
|C(t,y)|\le D(t)h(y),&7\le t\le13,\quad y\ge3.5,\\[2pt]
|C(t,y)|\le D(t)h(y),&t\ge13,\quad y\ge1.75.
\end{array}
\tag{2}
\]

The last continuation also uses the real smaller-child estimates and the
independent low-frequency estimate in beta2_right_tail_wronskian.md.
These estimates concern the same original \(X\) scale as this note.

## 1. Exact contour inequality

Put \(P(z)=z^{1+Bz}\), \(z=t+iy\), and \(a=t/2\).
The transformed convolution is

\[
F(z)=\frac{6e^z}{z^2}\int_0^zF(u)F(z-u)\,du.
\]

Deform its path through \(a\) and \(a+iy\). The two horizontal pieces
give the smaller-child posterior

\[
p_t(v)=\lambda(t)^2\frac{F(v)F(t-v)}{F(t)},\qquad 0<v<t/2,
\tag{3}
\]

which is a probability density, and the exact identity

\[
C(t,y)=\rho\,\mathbb E_t[R_z(v)C(t-v,y)]+\mathcal V(t,y),
\]

\[
\rho=e^{iy}(t/z)^2,\qquad
R_z(v)=\frac{P(z-v)P(t)}{P(z)P(t-v)}.
\tag{4}
\]

For all \(t>0\), \(|R_z(v)|\le2\). The algebraic power in \(P\) costs
at most \(t/(t-v)\le2\), while its exponential power costs at most one,
by integration of the real part of \(B(1+\log z)\) horizontally.
In fact

\[
|R_z(v)|\le1\quad\hbox{if }t-v\ge 2/B=7/6.
\tag{5}
\]

To see this, at \(s>0\),

\[
\Re(\log P)'(s+iy)-(\log P)'(s)
=\frac B2\log(1+(y/s)^2)
-\frac1s\frac{(y/s)^2}{1+(y/s)^2}\ge0
\]

when \(s\ge2/B\). Integrate with a minus sign from \(t-v\) to \(t\).
In particular (5) applies to every smaller child when \(t\ge3\).

Define

\[
\alpha=B\log2-1>0,\qquad
A(t)=e^{-\alpha t+2K(t/2)-K(t)}.
\tag{6}
\]

Convexity of \(K\) shows that \(A\) is decreasing.
If the global envelope \(h\) is available at tilt \(t/2\), the vertical
piece satisfies

\[
|\mathcal V(t,y)|\le A(t)h(y)H(t,y),
\tag{7}
\]

where the exact positive kernel is

\[
H(t,y)=\frac6{(t^2+y^2)^{3/2}}
\int_0^y
\sqrt{(t^2/4+r^2)(t^2/4+(y-r)^2)}
\frac{h(r)h(y-r)}{h(y)}\,dr.
\tag{8}
\]

For (7), the exponential powers of \(P\) contribute at most
\(2^{-Bt}\). Indeed
\(r\mapsto\Re[(a+ir)\log(a+ir)]\) is concave, and its symmetric sum
is maximal at \(r=y/2\). The remaining algebraic powers give exactly
the square-root factor and denominator in (8).

## 2. Scalar kernel certificates

Set \(u=r/y\), \(v=1-u\), \(X=y^2/160\), and \(c=t^2/(4y^2)\).
Then

\[
H(t,y)=6\int_0^1
\frac{\sqrt{(u^2+c)(v^2+c)}}{(1+4c)^{3/2}}
\left(\frac{1+X}{(1+Xu^2)(1+Xv^2)}\right)^5\,du.
\tag{9}
\]

The algebraic factor in (9) is at most \(1/4\), uniformly in
\(c\ge0\) and \(u\in[0,1]\). To verify this, put \(p=u(1-u)\).
The square of its numerator is \((p-c)^2+c\), a convex function of
\(p\in[0,1/4]\). At \(p=1/4\) the claimed bound reduces to
\((1+4c)^{-1/2}\le1\). At \(p=0\) it reduces to
\[
16c(1+c)\le(1+4c)^3,
\]
whose difference is \(1-4c+32c^2+64c^3>0\).

The script uses symmetry and 4096 cells on \([0,1/2]\). On a cell
\([u_0,u_1]\), let \(m=u_0^2\), \(n=(1-u_1)^2\). The rational factor
is bounded above by
\[
R_{m,n}(X)=\frac{1+X}{1+(m+n)X+mnX^2}.
\]
For \(m>0\), its maximum on \(X\ge X_0\) occurs at \(X_0\) or at
\[
X_*=\sqrt{1+(1-m-n)/(mn)}-1.
\]
For \(m=0\), its supremum is \(1/n\). These are elementary
one-variable derivative tests. Arb evaluates the resulting upper
Riemann sum with outward rounding.

Using the uniform algebraic bound gives the certified estimate

\[
\boxed{H(t,y)<4.5\quad(t>0,\ y>0).}
\tag{10}
\]

The actual computed upper bound is less than 4.456736.

For a sharper bound on \(0<t\le T,\ y\ge Y\), drop the denominator
\((1+4c)^{3/2}\), replace \(c\) by \(T^2/(4Y^2)\), and maximize the
rational factor over \(X\ge Y^2/160\) separately in each cell.
The same script certifies the following ceilings:

| \(T\) | \(Y\) | \(H(t,y)\) below |
|---:|---:|---:|
| 3 | 52 | .42 |
| 4 | 40 | 1.05 |
| 5 | 20 | 4 |
| 6 | 10 | 5.9 |
| 7 | 5 | 14 |
| 13 | 4 | 54 |

These ceilings are deliberately loose enough for a short certificate.

## 3. The base envelope through tilt 13

The positive transform disk certifies

\[
A(3)<.35,\quad A(4)<.147,\quad A(5)<.03,\quad
A(6)<.0013,\quad A(7)<.0000035.
\tag{11}
\]

The checks appear in high_frequency.py. At zero \(A(0)=1\).
Use the following frequency thresholds, each valid up to the specified
right endpoint:

| Tilt interval | Frequency threshold |
|---|---:|
| \([0,3]\) | 52 |
| \([3,4]\) | 40 |
| \([4,5]\) | 20 |
| \([5,6]\) | 10 |
| \([6,7]\) | 5 |
| \([7,13]\) | 4 |

The finite rectangle certificate proves \(|C(t,y)|\le h(y)\) below
these thresholds. For a first violation at a larger frequency, all
horizontal arguments have the same frequency and all vertical arguments
have smaller frequencies. At first contact they therefore obey \(h\).
Equations (4)-(8), monotonicity of \(A\), and the scalar table give a
strict contraction. The six certified upper bounds for the
horizontal-plus-vertical ratio are, respectively,

\[
.427,\quad .378,\quad .647,\quad .442,\quad .681,\quad .914.
\tag{12}
\]

For the first strip use \(2t^2/(t^2+y^2)\); for the remaining strips use
\(t^2/(t^2+y^2)\), by (5).
This excludes first contact and proves the first line of (2).
The case \(t=0\) is also supplied by the existing untilted certificate.

## 4. A bounded number of contour iterations

To construct a stronger seed, restrict for now to \(0\le t\le8\) and
\(y\ge25\). Start with the already established bound
\[
|C(t,y)|\le B_0(t)h(y),\qquad B_0(t)=1.
\]
For \(t\ge3\), equations (4), (5), (7), and (10) imply
\[
|C(t,y)|/h(y)
\le\frac{t^2}{t^2+625}\,
\mathbb E_t[B_n(t-v)]+4.5A(t)
\tag{13}
\]
whenever \(B_n\) is an upper bound at all smaller tilts.
Take the minimum of the right side and 1, and retain the bound 1
for \(t\le3\). Each iteration is a true upper bound; no assertion
about convergence of the iterations is used.

The script represents \(B_n\) by constants on parent blocks of width
\(\Delta=1/32\). It encloses the expectations in (13) by positive
upper Riemann sums with integration-cell width \(\delta=1/512\).
Here is the justification of those sums.

First \(F\) is increasing on the positive axis. Indeed
\[
(\log F)'(r)=1/r+B(1+\log r)+K'(r)
\ge B(2-\log B)>0,
\]
because \(K'(r)\ge0\), and the minimum of the first two terms occurs
at \(r=1/B\). Also
\[
(\log F)''(r)=K''(r)+B/r-1/r^2\ge0\qquad(r\ge1/B).
\tag{14}
\]
For a parent block \([T,T+\Delta]\) with \(T\ge3\), and for
\(v\le(T+\Delta)/2\), the ratio \(F(t-v)/F(t)\) decreases in \(t\)
by (14). All arguments concerned exceed
\((3-\Delta)/2>1/B\).
Finally \(\lambda(t)^2=12e^t/t^2\) increases for \(t\ge2\).

Consequently, on an integration cell \(v\in[a,b]\),
\[
p_t(v)\le
\lambda(T+\Delta)^2\,\frac{F(b)F(T-a)}{F(T)}.
\tag{15}
\]
The integration is enlarged from \([0,t/2]\) to
\([0,(T+\Delta)/2]\), which only increases a positive upper sum.
If \(v\) belongs to the \(j\)-th interval of width \(\Delta\), the
child tilt \(t-v\) belongs to the union of the two parent blocks
with indices \(i-j-1\) and \(i-j\). The script uses the larger of
their previous upper bounds.

All values of \(F\) in (15) are enclosed using the independently
certified positive transform disk. Four iterations of (13) give

\[
\sup_{7\le t\le8}\frac{B_4(t)}{D(t)}<.459528<1.
\tag{16}
\]

Thus \(|C|\le Dh\) for \(7\le t\le8,\ y\ge25\).
The separate finite rectangle certificate proves the same bound for
\(7\le t\le8,\ 3.5\le y\le25\). Together they give a global seed
on this tilt interval.

## 5. Finite continuation from tilt 8 through 13

Suppose the \(Dh\) bound has been continued up to a tilt \(t\ge8\).
For a horizontal child with \(t-v\ge7\), use
\[
D(t-v)/D(t)=e^v.
\]
For \(t-v<7\), use the base envelope \(h\).
The contour inequality divided by \(D(t)h(y)\), for \(y\ge3.5\),
is therefore bounded above by

\[
\frac{t^2}{t^2+3.5^2}
\left[
1+\mathbb E_t(e^v-1)
+\frac{\mathbb P_t(v>t-7)}{D(t)}
\right]+\frac{4.5A(t)}{D(t)}.
\tag{17}
\]

The expression overcounts the \(e^v\) contribution on the exceptional
event, which is harmless for an upper bound.
On each of the 160 parent blocks of width \(1/32\) in \([8,13]\),
the same upper sums (15) enclose
\(\mathbb E_t(e^v-1)\), using its right endpoint on each integration
cell. The exceptional probability is integrated from the smaller
threshold \(T-7\). Use \(D(T+\Delta)\) in the denominator and \(A(T)\)
in the numerator.

Every block satisfies a strict contraction. The largest certified
ratio in (17) is less than

\[
.947929<1.
\tag{18}
\]

First contact in the tilt is therefore impossible. The global seed
from Section 4 proves the second line of (2).

## 6. Continuation to every tilt beyond 13

The finite rectangle checks also prove \(|C|\le Dh\) on
\(12\le t\le13,\ 1.75\le y\le3.5\). Together with Section 5, this
gives the required global \(Dh\) seed above frequency \(1.75\)
on \([12,13]\).

The companion real-tilt argument proves, for all \(t\ge13\),

\[
\mathbb E_t e^v\le1+\frac{2.6}{\lambda},\qquad
\mathbb P_t(v>1)\le .6t\lambda^2e^{-.74\lambda},
\tag{19}
\]

\[
F(v)F(t-v)/F(t)\le1.2e^{-.74\lambda}
\qquad(1\le v\le t/2).
\]

At \(v=t/2\), equation (3) gives the exact identity
\[
A(t)=\frac t3\,p_t(t/2),
\]
so these same estimates imply
\[
A(t)\le .4t\lambda^2e^{-.74\lambda}.
\tag{20}
\]

At a first contact with \(Dh\), use the continued bound for \(v\le1\),
and the global \(h\) bound for \(v>1\). The horizontal contribution
is at most
\[
\frac{t^2}{t^2+Y^2}
\left[D(t)(1+2.6/\lambda)+.6t\lambda^2e^{-.74\lambda}\right]h(y),
\qquad Y=7/4.
\]
The vertical contribution is at most \(4.5A(t)h(y)\).

The saving in the main horizontal coefficient satisfies
\[
1-\frac{t^2}{t^2+Y^2}(1+2.6/\lambda)>\frac{.55}{t^2}.
\tag{21}
\]
Indeed \(\lambda(t)/t^2\) increases for \(t\ge13\), and the product
of the left side with \(t^2\) is increasing there. At 13 it exceeds
.5729903861, as checked by Arb.

After division by \(D(t)\), the two remainders together are at most
\[
\frac{2.4t\lambda^2e^{-.74\lambda}}{.0005e^{7-t}}
=400e^{-7}t^3\lambda^4e^{-.74\lambda}
<.365\lambda^7e^{-.74\lambda}.
\tag{22}
\]
Here \(e^t=\lambda^2t^2/12\) and \(t<\lambda(t)\) for \(t\ge13\).
The function \(\lambda^9e^{-.74\lambda}\) decreases throughout this
range. At 13 the bound
\[
.365\lambda^9e^{-.74\lambda}<6.893\cdot10^{-38}<.55
\tag{23}
\]
is certified. Thus (22) is smaller than the saving in (21).

The global \(h\) bound used above is supplied at earlier tilts by
the first two lines of (2), and thereafter by the independent
low-frequency envelope on \(y\le1.75\) and by \(D(t)h(y)\le h(y)\)
at larger frequencies. The low-frequency envelope was proved
independently of this high-frequency continuation. Thus induction
on bounded tilt intervals is not circular.
The uniform Fourier decay proved in Section 7 prevents a first contact
from escaping to infinite frequency.
The strict saving excludes contact and proves the last line of (2).

## 7. Uniform rapid decay on bounded tilt intervals

Here is a direct justification of the compactness assertion used for
first contact in the tilt. The already certified untilted envelope
gives \(|\phi(y)|=O(|y|^{-10})\), where \(\phi(y)=M(iy)\).
If \(|\phi(y)|\le C|y|^{-p}\) for large \(y\), symmetry in the
Beta(2,2) recursion gives

\[
\begin{aligned}
|\phi(y)|
&\le12\int_0^{1/2}u(1-u)
|\phi(uy)\phi((1-u)y)|\,du\\
&\le12C2^p y^{-p}
\int_0^{1/2}u|\phi(uy)|\,du\\
&\le12C2^p y^{-(p+2)}
\int_0^\infty r|\phi(r)|\,dr.
\end{aligned}
\]

The last integral is finite by the starting power-ten bound.
Iteration therefore gives decay of every fixed polynomial order.
After adjusting constants this is
\[
|\phi(y)|\le C_N(1+|y|)^{-N}
\]
for every \(N\).

Fix \(T>0\) and \(\varepsilon>0\). For each real \(y\), apply the
three-lines inequality on \(0\le\Re z\le2T\) to
\[
M(z)e^{\varepsilon(z-iy)^2}.
\]
On the imaginary boundary its modulus is at most
\[
C_N(1+|v|)^{-N}e^{-\varepsilon(v-y)^2}
\le C'_{N,\varepsilon}(1+|y|)^{-N}.
\]
For the last inequality use
\(1+|y|\le(1+|v|)(1+|v-y|)\), and absorb
\((1+|v-y|)^N e^{-\varepsilon(v-y)^2}\) into its finite supremum.
On the other boundary the modulus is at most
\(M(2T)e^{4\varepsilon T^2}\).
The analytic function is bounded on the closed strip because
\(|M(z)|\le M(\Re z)\) and all real exponential moments exist.

At \(z=t+iy\), with \(0\le t\le T\), the first boundary receives
three-lines weight at least \(1/2\). Since \(M(t)\ge1\), it follows that
\[
\sup_{0\le t\le T}|C(t,y)|
\le C''_{N,T,\varepsilon}(1+|y|)^{-N/2}.
\tag{24}
\]
In particular \(C(t,y)/h(y)\to0\) uniformly on every bounded tilt
interval. The same holds after division by the positive continuous
factor \(D(t)\). Thus a first violation at a finite tilt cannot
appear only at arbitrarily large frequencies.

## 8. Reproduction and dependencies

Run, with assertions enabled and python-flint 0.9.0 available:

    python3 high_kernel_constants.py
    python3 high_frequency.py

The first script is standalone. The second uses the companion disk.py
and positive_disk2500.pickle, with the certified parameters
\(R=14,L=512,d=.25,\log M_{\rm bound}=560\).
It regenerates every real \(F\)-grid enclosure on each run; no Fgrid
cache is used as a certificate input.

These scripts certify the scalar inequalities and real posterior
upper sums in this note. The base finite rectangles, the finite
\([7,8]\times[3.5,25]\) rectangle, the positive inversion strips, and
the low-frequency/real-tail estimates are separate named components.
All must be included when using (2) in a global density-curvature proof.
