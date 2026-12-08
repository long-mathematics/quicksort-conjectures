"""Certify the four-crossing exclusion for left tilts through 2000.

Called by check_critical_window.py. See notes/left-contact.md.
"""

from functools import lru_cache

from flint import arb as A
from flint import ctx


def certify(point):
    assert ctx.prec >= 144
    star = A("12.0094953987257").union(A("12.0094953987259"))
    K = A(".041")
    delta = A(2).log() - (2 * star + 1).digamma() + (star + 1).digamma()
    m0 = 4 ** (1 - star) * (2 * star).gamma() / star.gamma() ** 2
    assert m0 < 4
    assert A(".4") * A(".19") ** 11 < A("5e-9")
    assert A("1e18") * 2 * (A(5) / 12) ** 96 / (1 - A(5) / 12) < A("1e-15")
    assert 4 * (1 + A(".06") ** 2) ** 12 * (
        2688 * A(".06") ** 2 / (2 * (1 - A(".935") ** 2))
    ).exp() < A("1e18")

    def J(x):
        return ((1 + x) * (1 + x).log() + (1 - x) * (1 - x).log()) / 2

    nodes = [A.legendre_p_root(48, j, weight=True) for j in range(48)]
    grid = []
    for j in range(18):
        for t, w in nodes:
            r = (2 * j + 1 + t) / 40
            grid.append((r, J(r), w / 40 * m0 * (1 - r * r) ** (star - 1)))

    @lru_cache(None)
    def k(n, upper):
        t = A(n)
        if t <= A(".01"):
            return K * t * t / 30 if upper else A(0)
        c, d = (K, 30) if upper else (A(".021"), 35)
        a = c * (t + d)
        ratio = t / (t + d)
        val = sum(w * (-t * j + a * J(ratio * r)).exp() for r, j, w in grid)
        val += A(0, "1e-15")
        if upper:
            val += A("5e-9")
        return 2 * k(n / 2, upper) + t * delta + val.log()

    T = 2688
    l = A("7.125") / 48
    U = k(T, True)
    print("Log transform upper bound at 2688", U.str(12))

    def rate(n):
        return U - k(n, False) - (T - n) * l

    def data(y):
        f, r = point(-y)
        return y, 48 * f, 48 * r

    points = [data(A(i) / 16) for i in range(82, 111)]
    peak = A(0)
    for n in range(1000, 2001, 40):
        v = k(n, False)
        x, f, r = max((z for z in points if z[2] < n), key=lambda z: float(z[0]))
        u, g, b = next(z for z in points if z[2] > n)
        assert f > 0 and g > 0 and x < u and r < n < b
        z = ((g / f).log() + (b * u - r * x) / 48) * 48 / (b - r)
        h = f * (n * x / 48 - v + (n - r) * (z - x) / 48).exp()
        peak = peak.max(h * T / n)
    print("Scaled tangent bound", peak.str(8))
    assert peak < 247
    assert 247 * (K * 40**2 / (8 * 1015)).exp() < 250
    print("Exterior log ratios at 1700 and 2000", rate(1700).str(8), rate(2000).str(8))
    assert rate(1700) < -5 and rate(2000) < A("-1.68")
    assert T * A("-1.68").exp() / 1000 < 1
    assert 250 * A(-5).exp() < A(".241") * (15 / K).sqrt()
    assert 250 * A("-1.68").exp() < A(".241") * (1715 / K).sqrt()
    assert K * 48**2 / 2015 < A(".047")
    print("Left last-contact tilt exceeds 2000 in entropy units.")
