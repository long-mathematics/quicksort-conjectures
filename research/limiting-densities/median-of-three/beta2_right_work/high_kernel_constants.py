"""Arb bounds for the Beta(2,2) positive-contour vertical kernel.

This is a scalar kernel certificate, not a density-curvature certificate.
It needs python-flint==0.9.0 and no data files.
"""
from flint import arb as A, ctx

if not __debug__:
    raise SystemExit("Assertions must be enabled")
ctx.prec = 120


def ratio_upper(m, n, x0):
    """Supremum of (1+x)/(1+(m+n)x+mn x^2) for x>=x0."""
    if m == 0:
        return (1/n).upper()
    peak = (1+(1-m-n)/(m*n)).sqrt()-1
    x = x0 if peak < x0 else peak
    return ((1+x)/(1+(m+n)*x+m*n*x*x)).upper()


def vertical_bound(tmax, y0, cells=4096):
    """Upper bound for H_t(y), uniformly t<=tmax and y>=y0.

    The exact denominator (t^2+y^2)^(3/2) is weakened to y^3.
    The algebraic factor is frozen at y0; the rational Fourier-envelope
    ratio is maximized over all y>=y0 separately on every integration cell.
    """
    tmax, y0 = A(tmax), A(y0)
    x0 = y0*y0/160
    c = tmax*tmax/(4*y0*y0)
    total = A(0)
    for j in range(cells):
        u0 = A(j)/(2*cells)
        u1 = A(j+1)/(2*cells)
        v0, v1 = 1-u1, 1-u0
        ratio = ratio_upper(u0*u0, v0*v0, x0)
        algebra = ((u1*u1+c)*(v1*v1+c)).sqrt()
        total += algebra*ratio**5/(2*cells)
    return (12*total).upper()

def universal_vertical_bound(cells=4096):
    """Uniform in all t>0,y>0, using the algebraic factor <=1/4."""
    total = A(0)
    for j in range(cells):
        u0 = A(j)/(2*cells)
        u1 = A(j+1)/(2*cells)
        total += ratio_upper(u0*u0, (1-u1)**2, A(0))**5/(2*cells)
    return (3*total).upper()


def main():
    universal = universal_vertical_bound()
    assert universal < A("4.5")
    print("universal vertical kernel", universal, flush=True)
    # Real-tail-factor bounds are inputs here; their transform checks are
    # performed separately in high_frequency.py.
    rows = [
        (0, 3, 52, 2, "1", ".42"),
        (3, 4, 40, 1, ".35", "1.05"),
        (4, 5, 20, 1, ".147", "4.0"),
        (5, 6, 10, 1, ".03", "5.9"),
        (6, 7, 5, 1, ".0013", "14"),
        (7, 13, 4, 1, ".0000035", "54"),
    ]
    for lo, hi, y, multiplier, factor, ceiling in rows:
        kernel = vertical_bound(hi, y)
        assert kernel < A(ceiling), (hi, y, kernel)
        horizontal = A(multiplier)*hi*hi/(hi*hi+y*y)
        contraction = horizontal+A(factor)*A(ceiling)
        assert contraction < 1, (lo, hi, contraction)
        print("strip", lo, hi, "Y", y, "kernel", kernel,
              "contraction", contraction, flush=True)
    print("PASS: all six scalar high-frequency base contractions")


if __name__ == "__main__":
    main()
