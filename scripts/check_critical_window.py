"""Check extended spatial and Gaussian windows at the critical beta split.

Run with assertions enabled on a platform with fork. See notes/critical-window.md.
"""

from argparse import ArgumentParser
from math import factorial as fac
from multiprocessing import get_context

import check_beta_transition as v
from check_left_tilt import certify
from flint import acb as C
from flint import acb_mat as M
from flint import acb_poly as P
from flint import arb as A
from flint import arb_poly as AP
from flint import ctx


def setup():
    """Configure the shared frequency solver in this process and its children."""
    global G
    ctx.prec = v.work_prec = 900
    v.J, v.K = 224, 222
    v.h = A(1) / 10
    v.d = v.c * v.h
    v.kernel_error = "1e-139"
    v.residual_goal = "1e-58"
    ctx.prec = 800
    v.N = 96
    v.end = 520
    v.F = [fac(j) for j in range(2 * v.N + v.J + v.K + 1)]
    v.nodes = [(1 + (A(2 * j + 1) / (2 * v.N)).cos_pi()) / 2 for j in range(v.N)]
    G = [A.legendre_p_root(74, j, weight=True) for j in range(74)]


def sample(i):
    """Enclose weighted transform values at one parameter node."""
    ctx.prec = 3500
    a = A("12.0094953987258") + A("1e-13") * (A(2 * i + 1) / 12).cos_pi()
    v.initialize(a)
    v.prep()
    ps, es, bs = v.go()
    p0 = P(v.D)
    h = v.h
    rows = []
    b = A(1)
    q = A(0)
    err = []
    for n in range(v.end):
        er = es[n] / n ** (v.a - 1) if n else v.ms[v.J] * h**v.J / fac(v.J)
        val = (bs[n] / n ** (v.a - 1) + er).min(A(1)) if n else A(1)
        b = b.max(val * (A("2.04") * (n + 1) * h).exp())
        if n >= 43:
            q = q.max(val)
        for r, w in G:
            u = (1 + r) / 2
            z = n + u
            phi = (
                p0(u)
                if n == 0
                else ps[n](u)
                * (-v.I * v.d * z * (z.log() - v.shift)).exp()
                / z ** (v.a - 1)
            )
            rows.append(w * h * phi / 2)
        err.append(er)
    return v.pack(rows + err + [v.ms[80], b, q])


centers = [A(i) / 4 for i in range(-31, -23)] + [A(i) for i in range(-5, 90)]
J = 67


def block(n0):
    """Integrate the normalized spatial coefficients over 20 frequency cells."""
    ctx.prec = 220

    def weights(y, t):
        z = []
        f = -v.I * t
        for j in range(J + 1):
            z.append(y)
            y *= f / (j + 1)
        return z

    def phases(t):
        one = (-v.I * t / 4).exp()
        s = (v.I * t * 31 / 4).exp()
        z = []
        for _ in range(8):
            z.append(s)
            s *= one
        one = (-v.I * t).exp()
        s = (5 * v.I * t).exp()
        for _ in centers[8:]:
            z.append(s)
            s *= one
        return z

    t = [(n + (1 + r) / 2) / 10 for n in range(n0, n0 + 20) for r, w in G]
    mat = M([phases(x) for x in t])
    res = []
    for row in rows:
        xw = M([weights(y, x) for y, x in zip(row[n0 * 74 : (n0 + 20) * 74], t)])
        values = (xw.transpose() * mat).real
        res.append(v.pack([C(x) for x in values.entries()]))
    return res


def reduce(data, jobs=26):
    """Combine all cell blocks and add transform and quadrature errors."""
    global rows
    ctx.prec = 250
    rows = [v.unpack(row) for row in data]
    with get_context("fork").Pool(min(26, jobs)) as pool:
        blocks = pool.map(block, range(0, 520, 20), chunksize=1)
    out = []
    for i, row in enumerate(rows):
        errors = [x.real for x in row[-523:-3]]
        m, b, q = [x.real for x in row[-3:]]
        print("b q m", b.str(5), q.str(5), m.str(5), flush=True)
        assert b < 10 and q < A(".0022")
        ee = []
        for j in range(J + 1):
            ee.append(
                (
                    sum(er * (A(n + 1) / 10) ** j / 10 for n, er in enumerate(errors))
                    + 2
                    * 52 ** (j + 1)
                    * (A(1) / 20) ** 80
                    * (m.root(80) + 89) ** 80
                    / fac(80)
                )
                / fac(j)
            )
        print("inv", i, [z.str(4) for z in ee[:4]], flush=True)
        z = [v.unpack(blocks[k][i]) for k in range(26)]
        out.append(
            v.pack(
                [
                    C(sum(e).real + A(0, ee[k // len(centers)]))
                    for k, e in enumerate(zip(*z))
                ]
            )
        )
    return out


def prove(data):
    """Enclose curvature on the added intervals and integrate on the full window."""
    ctx.prec = 256
    lower, upper = A(-57) / 8, A(84)
    B = 80
    b = A("2.04")
    L = 52
    t0 = A(".08")
    Aerr = A("2e-45")
    assert 5 * A(61).exp() * A("1e-72") < Aerr
    assert 4 * 10 + Aerr * (b * L).exp() < B
    assert 4 * A(".0022") + Aerr < A(".025")
    assert A(".1") * L * A(1 + 2000 * L).log() < 61
    assert A(".1") * A(161).log() > 6 * t0
    for t in (t0, A(L)):
        w = A(".1") * t * A(2).log()
        assert (
            A("1.00002").log()
            + A(".005") * t
            + A(".2") / 2000
            - w
            - (1 - w / 11).log() / 2
            < 0
        )
    tail = [
        B**2 * (-b * L).exp() * L**j / (b - A(j) / L) / (1 - 2 ** (j + 1) * A(".027"))
        for j in range(3)
    ]
    print("tails", *[e.str(6) for e in tail], flush=True)
    rows = [v.unpack(row) for row in data]

    def error(j, x):
        return (
            tail[j]
            + Aerr * L ** (j + 1)
            + B * fac(J + 1) * x ** (J + 1 - j) / fac(J + 1 - j) / b ** (J + 2)
        )

    def spread(xs):
        """The sum of absolute interpolation weights is at most sqrt(11)."""
        p = xs[0].mid()
        return p + A(0, 4 * max(abs(z - p).upper() for z in xs))

    def bounds(i):
        c = centers[i]
        l = (c + centers[i - 1]) / 2 if i else c - A(1) / 8
        r = (c + centers[i + 1]) / 2 if i + 1 < len(centers) else c + A(1) / 2
        return l.max(lower), r.min(upper)

    total = [A(0) for _ in rows]
    toterr = A(0)
    signs = 0
    pol = {}
    for i, c in enumerate(centers):
        l, r = bounds(i)
        if l >= r:
            continue
        samples = [AP([z.real for z in row[i :: len(centers)]]) for row in rows]
        p = AP([spread([s[k] for s in samples]) for k in range(J + 1)])
        rad = abs(l - c).max(abs(r - c))
        for j, s in enumerate(samples):
            q = s.integral()
            total[j] += q(r - c) - q(l - c)
        toterr += (r - l) * error(0, rad)
        e = [A(0, error(j, rad)) for j in range(3)]
        pol[i] = (p, e)
        if r <= A("-5.75") or l >= 42 or (l <= A("-5.75") <= r) or (l <= 42 <= r):
            if l <= A("-5.75") <= r:
                r = A("-5.75")
            if l <= 42 <= r:
                l = A(42)

            def test(a, b, d=0, c=c, p=p, e=e):
                z = (a + b) / 2
                t = AP([z - c, 1])
                f = p(t)
                g = f.derivative()
                h = g.derivative()
                f += e[0]
                g += e[1]
                h += e[2]
                u = A(0, (b - a) / 2)
                det = (f * h - g * g + A(".001") * f * f)(u)
                if det < 0:
                    return 1
                if d >= 18:
                    raise ValueError(
                        (
                            a.str(12),
                            b.str(12),
                            f(u).str(8),
                            g(u).str(8),
                            h(u).str(8),
                            det.str(8),
                        )
                    )
                return test(a, z, d + 1) + test(z, b, d + 1)

            signs += test(l, r)

    mass = 1 - (spread(total) + A(0, toterr)) / A.pi()
    print("sign boxes", signs, "outside mass", mass.str(10))
    assert mass < A("3.4e-32")

    def point(x, verbose=True):
        y = A(x)
        for i, (p, e) in pol.items():
            if bounds(i)[0] <= y <= bounds(i)[1]:
                u = y - centers[i]
                f = p(u) + e[0]
                g = p.derivative()(u) + e[1]
                if verbose:
                    print(x, (f / A.pi()).str(8), (g / f).str(8))
                return f / A.pi(), g / f
        raise ValueError(x)

    print("position density score")
    left, sl = point("-7.125")
    assert left < A("5e-34") and 56 < sl < 57
    f1, _ = point("-6.625")
    r2 = point("-6.5")[1]
    r3 = point("-6.4375")[1]
    f2, r4 = point("-6.375")
    assert f1 > A("9e-24") and f2 > A("7e-20") and point("-6.25")[1] > 0
    assert r2 - r3 > 1 and r3 - r4 > 1
    r5, r6, r7 = [point(x)[1] for x in (62, 63, 64)]
    assert r5 < 0 and r5 - r6 > A(".003") and r6 - r7 > A(".003")
    assert point(65)[0] > A("5e-24")
    assert -2 < point(84)[1] < 0
    print("Extended window verified.")
    certify(lambda x: point(x, verbose=False))
    return pol, bounds


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=6)
    jobs = parser.parse_args().jobs
    setup()
    with get_context("fork").Pool(min(6, jobs)) as pool:
        data = pool.map(sample, range(6))
    prove(reduce(data, jobs))
