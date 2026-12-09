"""Check contour truncation bounds for the critical beta right saddle.
See notes/critical-contour-remainders.md for the integral estimates.
"""

from check_tilted_tail import lower_grid, real_grid
from critical_saddle_model import COEFFICIENTS
from flint import arb as A
from flint import ctx


def check():
    ctx.prec = 120
    a = A("12.0094953987258") + A(0, "1e-13")
    mu = (2 * a + 1).digamma() - (a + 1).digamma()
    d = mu / a
    c = (a + 1).digamma()
    P = (((2 * a + 1).lgamma() - (a + 1).lgamma()) / a).exp()

    def n(t):
        return P * (d * t).exp() / t

    tmin = A(86)
    tmax = A(235)
    lo = n(tmin).lower()
    hi = n(tmax).upper()
    r1 = 1 - ((A(200).log() - c + A(".021")) + A(".0285") * 200) / lo
    r2 = A(".658") - ((12 * lo).log() - c + A(".021")) / lo

    def tail(x, r):
        return ((a - 1) * A(x).log() - r * x - a.lgamma()).exp() / (r - (a - 1) / x)

    p1 = tail(160, r1)
    p2 = tail(200, r2)
    # far T p_T(12)/2, p_T(12) <= n (12n)^(a-1) e^-12 n r2 /Gamma(a); stronger bound t<=235.
    pfar = tmax / 2 * lo * ((a - 1) * (12 * lo).log() - 12 * r2 * lo - a.lgamma()).exp()
    ptotal = hi * (p1 + p2 + pfar)
    print("n lower/upper, r1 r2", lo.str(10), hi.str(10), r1.str(10), r2.str(10))
    print("scaled residual, components", ptotal, hi * p1, hi * p2, hi * pfar)
    assert a / lo < 12 * r2 and lo > 26 and hi < 41000 and ptotal < A("1e-23")
    Klo = lower_grid(86)[8 * 86]
    Kup = real_grid(43)[8 * 43]
    print("K gap", Klo - 2 * Kup)
    v = hi * 2 * 10**7 * (2 * Kup - Klo).exp()
    print("scaled vertical", v)
    assert v < A("1e-95")

    assert ((12 * lo).log() - c + A(".021")) > 1
    assert r1 > (a - 1) / 160 and r2 > (a - 1) / 200
    assert 4 <= A("11.99") * (-(c + A(".66")).exp() / lo).exp()
    assert a - ((a * A(160).log() - 160 - a.lgamma()).exp() / (1 - a / 160)) > A(
        "11.99"
    )
    print("Truncated smaller-child mean exceeds 4/lambda.")

    bb = sum(
        abs(k) * (A(2) ** i + A(2) ** (-i)) / 2
        for i, k in enumerate(A(v) for v in COEFFICIENTS)
    )
    angle = A(".45")
    v = A("6.2")
    x = A(160)
    assert d * 8 < angle
    assert x / n(86) * (1 + (A(8) / 86) ** 2).sqrt() < v
    xmin = x * angle.cos() / (1 + (A(8) / 86) ** 2).sqrt()
    assert xmin > 143
    # Bernstein ellipse 2 covers z-s v throughout this segment.
    assert (A(1) / A("1.25")) ** 2 + (2 * (8 + v) / 171 / A(".75")) ** 2 < 1
    D = (d + 1 / A(86)) * v / 2 / (1 - v / 86)
    assert (
        tmin - v > 0
        and A(2) * ((A("158.5") - (86 - v)).max(235 - A("158.5"))) / 171 < 1
    )
    lr = (x.log() - c - (a + 1) * d / 2) ** 2 + angle**2
    assert xmin.log() > c + (a + 1) * d / 2
    LH = lr.sqrt() + d * v / 2 - (1 - v / 86).log() + (a + 1) / (2 * (86 - v)) + bb
    # Worst-case magnitude bound on physical M(v).
    arc = (
        hi
        * 320
        / a.gamma()
        * x ** (a - 1)
        * (-xmin + x * D + v * LH + A(".02") * v).exp()
    )
    print(
        "Endpoint arc Re x lower / Chebyshev bound / xD / v(log x+H)",
        xmin.str(8),
        bb.str(8),
        (x * D).str(8),
        (v * LH).str(8),
    )
    print("Scaled closing-arc integral", arc.str(9))
    assert arc < A("1e-12")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    check()
