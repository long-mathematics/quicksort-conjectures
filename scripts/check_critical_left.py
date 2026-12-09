"""Prove the entire left spatial gap at the critical beta parameter.

Basis and error bounds are in notes/critical-left-inversion.md.
Run with assertions enabled on a system supporting fork.
"""

from argparse import ArgumentParser
from math import ceil, factorial
from multiprocessing import get_context

import check_critical_window as window
from flint import acb as C
from flint import acb_poly as CP
from flint import arb as A
from flint import ctx

QUADRATURE_NODES = []


def setup(pol, bounds):
    """Share the density polynomials and positive quadrature rule with the workers."""
    global PIECE_ERRORS
    PIECE_ERRORS = [(e[0].rad(), *bounds(i)) for i, (p, e) in pol.items()]
    QUADRATURE_NODES.clear()
    ctx.prec = 150
    xn = [A.legendre_p_root(162, j, weight=True) for j in range(162)]
    for i, (p, e) in pol.items():
        l, r = bounds(i)
        c = window.centers[i]
        w = (r - l) / 2
        center = (r + l) / 2
        if w == 0:
            continue
        for n, gh in xn:
            y = center + n * w
            val = (p(y - c) + e[0]) / A.pi()
            # Enclose the true density, then truncate roundoff signs using positivity.
            val = val.max(0)
            QUADRATURE_NODES.append((-y / 48, gh * w * val))


def row(arg):
    """Sample the centered atomic transform and enclose its analytic error."""
    _, t, h = arg
    ctx.prec = 120
    # Work in entropy coordinates, tilted by +t after reflection.
    # All half-step widths below are exact binary fractions.
    t, h = A(t), A(h)
    yend = max(600, float(t + h / 2) * 0.8) + 3 * float(h)
    n = 8 * (ceil(yend / float(h)) + 2)
    x = QUADRATURE_NODES
    # Center real and imaginary phases at a dyadic number near the tilted mean.
    initial = [(t * z).exp() * w for z, w in x]
    mass = sum(initial)
    mid = (sum(v * z for (z, w), v in zip(x, initial)) / mass).mid()
    mid = A(round(float(mid) * 65536)) / 65536
    # The LHS is exp(-t*mid) M(t+iy) exp(-iy mid).
    kept = []
    drop = A(0)
    c = (t * mid).exp()
    for (z, w), v in zip(x, initial):
        if v.upper() < mass.lower() * A("1e-25"):
            drop += v.upper() / c * (3 * h * abs(z - mid)).exp()
        else:
            vn = v / c
            drop += vn.rad() * (3 * h * abs(z - mid)).exp()
            kept.append((z - mid, vn.mid()))
    assert n * float(h) / 8 + float(t) + 3.9 * float(h) < 2200

    def window_error(d):
        ell = t + d
        wt = lambda x: (ell * (x - mid)).exp()
        pe = sum(
            rad * (hi - lo) / A.pi() * wt(-lo / 48).max(wt(-hi / 48))
            for rad, lo, hi in PIECE_ERRORS
        )
        left = (
            A("3.4e-32") * wt(-A(84) / 48)
            if ell >= 0
            else (A("3.4e-32").sqrt() * (2 * ell**2 - ell * mid).exp())
        )
        right = (A("322.375") - (2688 - ell) * A("7.125") / 48 - ell * mid).exp()
        qe = A("1e-88") * wt(-A(84) / 48).max(wt(A("7.125") / 48))
        return 2 * pe + left + right + qe

    width = (A("1.5") if t == 1 else 3) * h
    strip_error = window_error(width).max(window_error(-width))
    # Radius 5h real extremal exponential moments for the atomic quadrature law.
    extremal = sum(v * ((5 * h * z).exp() + (-5 * h * z).exp()) for z, v in kept)
    step = [(C(0, (h / 8) * z)).exp() for z, v in kept]
    vs = [C(v) for z, v in kept]
    # Accumulate the Fourier sums at equally spaced frequencies.
    out = []
    for i in range(n + 1):
        z = sum(vs)
        out.append(z)
        vs = [v * s for v, s in zip(vs, step)]
        # Recompute phases periodically to limit interval growth.
        if i % 32 == 31:
            vs = [v * C(0, (i + 1) * (h / 8) * z).exp() for z, v in kept]
    return out, strip_error + drop, extremal


def err(a, r):
    R = A(r)
    e = a * R / (5 - R)
    for j in range(1, 9):
        e *= (R**2 + (A(j) / 8) ** 2) / (25 - (A(j) / 8) ** 2)
    return e.upper()


def strip(job):
    """Interpolate the normalized atomic transform on each frequency rectangle."""
    j, t, h = job
    z, approximation_error, amplitude_bound = row(job)
    t, h = A(t), A(h)
    # Retain a factor of two in the exterior and quadrature error.
    scale = z[0].real.mid()
    e = 2 * approximation_error / scale
    a = amplitude_bound / scale
    assert a < 12, (j, a)
    zz = [x / scale for x in z]
    nodes = [C(0, A(i) / 8) for i in range(-8, 9)]
    polys = [
        CP.interpolate(
            nodes,
            [zz[k] if k >= 0 else zz[-k].conjugate() for k in range(i - 8, i + 9)],
            algorithm="barycentric",
        )
        for i in range(0, len(zz) - 8, 8)
    ]
    return t, h, polys, err(a, ".711"), err(a, ".90"), e


def run(job):
    """Check the inequalities for every tilt and frequency covered by this strip."""
    j = job[0]
    t, h, T, e, E, eb = strip(job)
    er = C(A(0, e + eb), A(0, e + eb))
    ps = [
        [
            p,
            p.derivative(),
            p.derivative().derivative(),
            p.derivative().derivative().derivative(),
        ]
        for p in T
    ]
    de = [
        C(
            A(
                0,
                E * factorial(k) / A(".18") ** k
                + eb * factorial(k) / (A(".6") if t == 1 else 2) ** k,
            ),
            A(
                0,
                E * factorial(k) / A(".18") ** k
                + eb * factorial(k) / (A(".6") if t == 1 else 2) ** k,
            ),
        )
        for k in range(4)
    ]

    def der(i, z, k=2):
        b = [ps[i][l](z) + de[l] for l in range(k + 1)]
        a = b[1] / b[0]
        if k == 1:
            return a.real / h
        dd = b[2] / b[0] - a * a
        if k == 2:
            return dd.real / h**2
        return (b[3] / b[0] - 3 * a * dd - a**3).real / h**3

    def var(l, r, n):
        d = A((l + r) / 2, (r - l) / 2)
        s = t + h * d
        v = der(0, C(d))
        z = s * v
        if z < A(".0335") - A(2) / s and z > A(".0279"):
            return
        assert n < 20, ("variance", j, s, z)
        m = (l + r) / 2
        var(l, m, n + 1)
        var(m, r, n + 1)

    if t - h / 2 >= 400:
        var(-0.5, 0.5, 0)

    def test(i, l, r, k, b, n):
        d = A((l + r) / 2, (r - l) / 2)
        s = t + h * d
        z = C(d, A((k + b) / 2, (b - k) / 2))
        y = (i + z.imag) * h
        kept = (t - h / 2 >= 400) and (i + k) * h <= A(".8") * (t + h * r)
        H = 20000 + 450 * s
        if i == 0:
            v = der(0, z)
            ok = v > 10 / H
            if kept:
                ok = (
                    ok
                    and v * s > A(".0252")
                    and v * s < A(".0302")
                    and abs(der(0, z, 3) * s * s) < A(".0336")
                )
            if ok:
                return
        else:
            f = T[i](z) + er
            L = abs(f / (T[0](d).real + A(0, e + eb)))
            ok = L * (1 + y * y / H) ** 5 < 1
            if kept and ok:
                d0 = d.mid()
                y0 = y.mid()
                z0 = C(d0, z.imag.mid())
                v = (ps[i][1](z) + de[1]) / (T[i](z) + er)
                arg = (
                    ((T[i](z0) + er) * C(0, -y0 * der(0, C(d0), 1)).exp()).arg()
                    + (d - d0) * (v.imag - h * y * der(0, C(d)))
                    + (y - y0) * (v.real / h - der(0, C(d), 1))
                )
                ok = (
                    L < (-A(".0126") * y * y / s).exp()
                    and L > (-A(".0151") * y * y / s).exp()
                    and abs(arg) < A(".0056") * y**3 / s**2
                )
            if ok:
                return
        assert n < 27, (
            "CF",
            j,
            i,
            s,
            y,
            kept,
            (L if i else v),
            (arg if "arg" in locals() else 0),
        )
        if r - l > b - k:
            x = (r + l) / 2
            test(i, l, x, k, b, n + 1)
            test(i, x, r, k, b, n + 1)
        else:
            x = (b + k) / 2
            test(i, l, r, k, x, n + 1)
            test(i, l, r, x, b, n + 1)

    ymax = max(A(570), A(".8") * (t + h / 2)) if t - h / 2 >= 400 else A(570)
    for i in range(len(T)):
        if (i - 0.5) * h >= ymax:
            break
        test(i, -0.5, 0.5, 0 if i == 0 else -0.5, 0.5, 0)
    assert (len(T) - 0.5) * h >= ymax
    return j


def ratio_bound(x, z, r, N=1024):
    S = A(0)
    for j in range(N):
        a = A(j) / (2 * N)
        b = 1 - A(j + 1) / (2 * N)
        m = a * a / (a + r * (1 - a))
        n = b * b / (b + r * (1 - b))
        if z is None:
            term = 1 / (n * (1 + x * m))
        else:
            term = 1 / (
                ((1 + (m + n) * x) / (1 + x)).min((1 + (m + n) * z) / (1 + z))
                + m * n * x * x / (1 + x)
            )
        S += term**5
    return S / N


def ratio_intervals(x, z, depth=0):
    r = A(1).min(z / 16)
    if ratio_bound(x, z, r) < 1:
        return 1
    if depth >= 16:
        assert ratio_bound(x, z, r, 8192) < 1, (x, z, r, ratio_bound(x, z, r, 8192))
        return 1
    mid = (x + z) / 2
    return ratio_intervals(x, mid, depth + 1) + ratio_intervals(mid, z, depth + 1)


def scalar():
    ctx.prec = 130
    c = A(".9665")
    small = A(".959")
    alpha = A("12.0094953987257").union(A("12.0094953987259"))
    assert (alpha + 1) / (c + (alpha + 1) / 400) > 13
    prob = 2 * (-A(".5") * A(".95") * (1 - A(800) / 1024) ** 2 * 1024).exp()
    assert prob < A("2e-10")
    assert 2 * c * 13 * (1 - prob) - (c - small) * 1024 * prob - alpha > alpha + 1
    eps = A("1e-9")
    gamma = A(".009")
    assert (-400 * eps).exp() + prob * (400 * gamma).exp() < 1
    assert A(".0126") * A(".8") ** 2 < gamma
    gap = A(".0335") - A(".0279") * (1 - eps / gamma)
    assert gap < A(".00561")
    assert A(".0126") * eps / gamma < A("2e-9")
    assert (
        A(".8") * 1024 > 570
        and A(570) ** 2 > 16 * 20000
        and A(570) ** 2 / (20000 + 450 * 1024) > A(".3")
    )
    # 162-point rule exact through 323; spatial density polynomial has degree 67.
    R = A(2200) / 96
    assert 2 * 100 * 92 * R.exp() * R**257 / factorial(257) < A("1e-88")

    def gaussian(n, b):
        val = A.pi().sqrt() / (2 * b.sqrt())
        for j in range(1, n + 1):
            val *= (2 * j - 1) / (2 * b)
        return val

    Q = A(".8") * A(2000).sqrt()
    aa = A(".0151")
    bb = A(".0126")
    tail = gaussian(1, aa) * (Q * aa.sqrt()).erfc() + Q * (-aa * Q**2).exp() / (2 * aa)
    main = gaussian(1, aa) - tail
    D = A(".00561")
    P = A(".0056") / A(2000).sqrt()
    phase = (
        D * gaussian(2, bb)
        + 2 * D.sqrt() * P * gaussian(3, bb)
        + P * P * gaussian(4, bb)
    ) / 2
    excess = 2 * (gaussian(1, bb - A("2e-9")) - gaussian(1, bb))
    H = A(450) + A(20000) / 2000
    X = Q**2 / H
    power = 10 * X / (1 + X)
    high = Q**3 * (1 + X) ** (-5) / (power - 3)
    margin = main - phase - excess - high
    print(
        "Gaussian main, phase loss, bad-leaf loss, high-frequency cost, positive margin"
    )
    print(*[e.str(10) for e in (main, phase, excess, high, margin)])
    assert margin > 20


def verify(data, jobs):
    poly, bounds = window.prove(data)
    setup(poly, bounds)
    specs = []
    for start, end, width in [
        (0, 32, 2),
        (32, 96, 4),
        (96, 256, 8),
        (256, 512, 16),
        (512, 1024, 16),
    ]:
        for i in range(start, end, width):
            specs.append((len(specs), i + width / 2, width))
    with get_context("fork").Pool(min(jobs, len(specs))) as pool:
        verified = pool.map(run, specs, chunksize=1)
    assert sorted(verified) == list(range(100))
    print("Passed 100 real-tilt strips with continuous frequency bounds.")
    assert ratio_bound(A(128), None, A(1)) < 1
    print("Envelope ratio rectangles", ratio_intervals(A(".3"), A(128)))
    scalar()
    print("Strict left log curvature verified.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=8)
    jobs = parser.parse_args().jobs
    window.setup()
    with get_context("fork").Pool(min(6, jobs)) as pool:
        data = pool.map(window.sample, range(6))
    verify(window.reduce(data, jobs), jobs)
