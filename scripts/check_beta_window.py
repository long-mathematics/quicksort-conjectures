"""Certify a wide interval of curvature near the beta transition.

See notes/beta-window.md. All interpolation nodes and Fourier samples are
regenerated from scratch. The largest matrices are shared across fork.
"""

from argparse import ArgumentParser
from math import factorial as fac
from multiprocessing import get_context

import check_beta_transition as v
from flint import acb as C
from flint import acb_mat as M
from flint import acb_poly as P
from flint import arb as A
from flint import arb_mat as AM
from flint import arb_poly as AP
from flint import ctx

ctx.prec = 192
J = 46
Q = 50
count = 32
centers = range(-6, 43)
I = C(0, 1)


def grids():
    """Precompute spatial phases at all quadrature nodes."""
    global G, phase
    ctx.prec = 640
    G = [A.legendre_p_root(Q, j, weight=True) for j in range(Q)]
    ctx.prec = 160

    def row(t):
        one = (-I * t).exp()
        s = (-centers.start * I * t).exp()
        z = []
        for _ in centers:
            z.append(s)
            s *= one
        return z

    phase = M([row((n + (r + 1) / 2) / 10) for n in range(v.end) for r, w in G])


def sample(i):
    """Enclose normalized derivatives through order 46 at all selected centers."""
    ctx.prec = 3000
    a = (A(2401) + (A(2 * i + 1) / (2 * count)).cos_pi()) / 200
    v.initialize(a)
    v.prep()
    ps, es, bs = v.go()
    m = v.ms
    h = v.h
    p = P(v.D)
    b = A(1)
    q = A(0)
    rows = []
    error = [A(0)] * (J + 1)
    for n in range(v.end):
        er = es[n] / n ** (v.a - 1) if n else m[160] * h**160 / fac(160)
        val = (bs[n] / n ** (v.a - 1) + er).min(A(1)) if n else A(1)
        b = b.max(val * (A("2.04") * (n + 1) * h).exp())
        if n >= 43:
            q = q.max(val)
        for r, w in G:
            u = (1 + r) / 2
            z = n + u
            phi = (
                p(u)
                if n == 0
                else ps[n](u)
                * (-I * v.d * z * (z.log() - v.shift)).exp()
                / z ** (v.a - 1)
            )
            rows.append((w * h * phi / 2, z * h))
        for j in range(J + 1):
            error[j] += er * h * ((n + 1) * h) ** j / fac(j)
    assert b < 36 and q < A(".0022")
    ctx.prec = 160

    def weights(phi, t):
        z = []
        f = -I * t
        for j in range(J + 1):
            z.append(phi)
            phi *= f / (j + 1)
        return z

    mat = M([weights(*r) for r in rows])
    vals = (mat.transpose() * phase).real
    errors = [
        A(
            0,
            error[j]
            + 2
            * 29 ** (j + 1)
            * (h / 2) ** 54
            * 2**53
            * (m[54] + 42**54)
            / fac(54)
            / fac(j),
        )
        for j in range(J + 1)
    ]
    return [
        [
            ((z + errors[j]).mid().man_exp(), (z + errors[j]).rad().man_exp())
            for z in row
        ]
        for j, row in enumerate(vals.tolist())
    ]


def verify(data, *, polynomials_only=False):
    """Interpolate in a, test the determinant and enclose the integrated mass."""
    ctx.prec = 256
    tails = v.weights(derivative=False)[0]
    assert 5 * A(84).exp() * 300 ** (-A(count)) < A("1e-42")
    transform = AM(
        [
            [
                ((A(2 * j + 1) * i) / (2 * count)).cos_pi() * (2 if i else 1) / count
                for j in range(count)
            ]
            for i in range(count)
        ]
    )
    basis = [AP([1]), AP([0, 1])]
    for k in range(2, 15):
        basis.append(2 * basis[1] * basis[-1] - basis[-2])

    def polynomials(ix):
        T = transform * AM([[A(*r[k][ix]) for k in range(J + 1)] for r in data])
        p = []
        e = []
        for k, col in enumerate(zip(*T.tolist())):
            p.append(sum(z.mid() * b for z, b in zip(col, basis)))
            e.append(
                sum(z.rad() for z in col[:15])
                + sum(abs(z) for z in col[15:])
                + A("1e-42") * 29 ** (k + 1) / fac(k)
            )
        err = []
        for j in range(5 if polynomials_only else 3):
            u = sum(e[k] * fac(k) / fac(k - j) / 2 ** (k - j) for k in range(j, J + 1))
            err.append(
                A(
                    0,
                    tails[j]
                    + u
                    + v.B
                    * fac(J + 1)
                    / v.b ** (J + 2)
                    / fac(J + 1 - j)
                    / 2 ** (J + 1 - j),
                )
            )
        return p, err

    polys = [polynomials(i) for i in range(len(centers))]
    if polynomials_only:
        return polys
    u0 = A(-1)
    u1 = 200 * A("12.0094953987259") - 2401

    def certify(i):
        p, err = polys[i]
        by_x = [AP([pk[j] for pk in p]) for j in range(15)]

        def check(l, r, b, t, depth):
            u = l.union(r)
            z = (b + t) / 2
            if centers[i] < -3:
                f = AP([])
                for q in reversed(by_x):
                    f = f * u + q(AP([z, 1]))
            else:
                a = AP([pk(u) for pk in p])
                f = a(AP([z, 1]))
            g, h = f.derivative(), f.derivative().derivative()
            f += err[0]
            g += err[1]
            h += err[2]
            d = f * h - g * g
            bnd = d(A(0, (t - b) / 2))
            if bnd < 0:
                return 1
            if depth > 24:
                raise ValueError(
                    centers[i],
                    l.str(7),
                    r.str(7),
                    b.str(7),
                    t.str(7),
                    bnd.str(6),
                    f[0].str(6),
                )
            m = (l + r) / 2
            if depth % 3 == 0 or depth == 1:
                return check(l, r, b, z, depth + 1) + check(l, r, z, t, depth + 1)
            return check(l, m, b, t, depth + 1) + check(m, r, b, t, depth + 1)

        x = centers[i]
        a, b = A("-.5"), A(".5")
        if x == -6:
            a = A(".25")
        if x == 42:
            b = A(0)
        if x == 6:
            return check(u0, u1, a, v.xstar - A(".01") - x, 0) + check(
                u0, u1, v.xstar + A(".01") - x, b, 0
            )
        return check(u0, u1, a, b, 0)

    total = sum(certify(i) for i in range(len(centers)))
    print("Sign boxes outside the contact window", total)
    area = AP([])
    for center, (p, err) in zip(centers, polys):
        lo = A(".25") if center == -6 else A("-.5")
        hi = A(0) if center == 42 else A(".5")
        area += (
            sum(
                pk * ((hi ** (k + 1) - lo ** (k + 1)) / (k + 1))
                for k, pk in enumerate(p)
            )
            + (hi - lo) * err[0]
        )
    outside = 1 - area(u0.union(u1)) / A.pi()
    assert A("6e-14") < outside < A("8e-14")
    print("Probability outside [-5.75, 42]", outside.str(12))
    print(
        "All signs are strictly negative outside the contact window in the tested range."
    )

    gaussian_bands(polys, u0, u1)


def gaussian_bands(polys, u0, u1):
    """Certify the point data in notes/gaussian-window.md."""
    points = [
        "-5.75",
        "-5.1",
        "-5",
        "-4.85",
        "-4.75",
        "-4.7",
        "0",
        "21",
        "22",
        "23",
        "25",
        "26",
        "42",
    ]

    # Each triple is (far endpoint, near endpoint, left-shifted
    # comparison point), expressed in Z coordinates. See rank-window.md.
    bands = [
        ("29", "28", "28.05", "4.5e-10", "1.4e-9", ".004"),
        ("-5.29", "-5.2", "-5.24", "1.7e-10", "1.2e-9", ".3"),
        ("36", "35", "35.05", "9e-13", "4.5e-12", ".003"),
        ("-5.6", "-5.54", "-5.55", "9e-13", "4.5e-12", ".003"),
    ]
    points += ["-5.7", "41.95"] + [x for band in bands for x in band[:3]]

    def evaluate(x):
        c = round(float(x))
        p, err = polys[c - centers.start]
        z = A(x) - c
        f = sum(pk * z**k for k, pk in enumerate(p))
        g = sum(k * pk * z ** (k - 1) for k, pk in enumerate(p) if k)
        return f, g, err

    data = [evaluate(x) for x in points]
    for j in range(64):
        u = (u0 + (u1 - u0) * j / 64).union(u0 + (u1 - u0) * (j + 1) / 64)
        f, r = {}, {}
        for x, (p, g, err) in zip(points, data):
            val = p(u) + err[0]
            f[x] = val / A.pi()
            r[x] = (g(u) + err[1]) / val
        assert r["-5.75"] < 23 and r["42"] > -1
        assert r["-4.7"] > 0 and A("-.4") < r["0"] < 0
        assert r["-5"] - r["-4.85"] > 1
        assert r["-4.85"] - r["-4.75"] > A(".6")
        assert f["-5.1"] > A("5e-8") and f["-4.75"] > A("2e-6")
        assert r["22"] - r["23"] > A(".005")
        assert r["23"] - r["25"] > A(".009")
        assert r["25"] < A("-.75")
        assert f["22"] > A("1e-7") and f["26"] > A("5e-9")
        # Use X=-Z, but index the point values by the original Z coordinate.
        assert f["-5.7"] < A("4e-12") and f["41.95"] < A("1e-14")
        for far, near, width, lower, upper, gain in bands:
            # Bounds for the two tail probabilities and the integrated
            # negative second derivative of the translated CDF in the note.
            a = A(far)
            if a > 0:
                mass_lo = f[far] * (1 - (a - 42).exp())
                mass_hi = A("8e-14") + f[near] / (-r[near])
                gap = (r[width] - r[far]) * A("-.05").exp()
                assert r[near] < 0
            else:
                mass_lo = f[far] * (1 - (-23 * (a + A("5.75"))).exp()) / 23
                mass_hi = A("8e-14") + f[near] / r[near]
                gap = r[width] - r[near]
                assert r[near] > 0
            assert mass_lo > A(lower) and mass_hi < A(upper) and gap > A(gain)
    print("Rank comparison bands verified on 64 parameter intervals.")
    print("Gaussian comparison band bounds verified on 64 parameter intervals.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=16)
    jobs = parser.parse_args().jobs
    grids()
    with get_context("fork").Pool(jobs) as pool:
        data = pool.map(sample, range(count), chunksize=1)
    verify(data)
