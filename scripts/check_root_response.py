"""Compare the root and descendant derivatives at the local beta transition.

See notes/root-response.md and notes/split-response.md. Uses the window
solver with additional left centers.
"""

from argparse import ArgumentParser
from multiprocessing import get_context

import check_beta_window as window
from flint import arb as A
from flint import arb_poly as AP
from flint import ctx

centers = range(-33, 43)


ctx.prec = 128
star = A("12.0094953987257").union(A("12.0094953987259"))
x = A("5.622817253485", "2e-11")
mu = (2 * star + 1).digamma() - (star + 1).digamma()
beta = (2 * star).gamma() / star.gamma() ** 2
assert beta < 2 * 10**7 and -27 < x - 48 * mu < -26
Q2 = 20
G = [A.legendre_p_root(Q2, j, weight=True) for j in range(Q2)]


def variance_derivative(a):
    """Derivative of Var(48 Y_a), in terms of Hurwitz zeta values."""

    def g(t):
        z = t + 1
        return z * A(2).zeta(z), A(2).zeta(z) - 2 * z * A(3).zeta(z)

    b, db = g(a)
    c, dc = g(2 * a)
    return 48**2 * (db - 2 * dc - (b - c) / a) / a


def evaluate(polys):
    global r, fstar, F, ztable
    ctx.prec = 128
    u0 = 200 * star - 2401
    F = {}
    for c, (p, e) in zip(centers, polys):
        f = AP([pk(u0) / A.pi() for pk in p])
        F[c] = []
        for error in e:
            F[c].append(f + 2 * error / A.pi())
            f = f.derivative()
        assert len(F[c]) == 5
    fstar = F[6][0](x - 6)
    r = F[6][1](x - 6) / fstar
    print("constants", fstar.str(15), r.str(15), mu.str(15), beta.str(15), flush=True)
    assert abs(r) < 1
    ztable = []
    for i in range(96):
        a = A("-5.75") + A(i) / 2
        b = (a + A(".5")).min(A(42))
        for s, w in G:
            z = (a + b + (b - a) * s) / 2
            c = round(float(z))
            assert abs(z - c) < A(".5001")
            ztable.append((z, w * (b - a) / 2 * F[c][0](z - c)))


def work(i):
    ctx.prec = 128
    res = A(0)
    heat = A(0)
    for s, w in G:
        u = A(".01") + A(".0014") * (i + (1 + s) / 2)
        v = 1 - u
        coeff = w * A(".0014") * beta * (u * v) ** (star - 1) / v
        b = (x - 48 * (mu + u * u.log() + v * v.log())) / v
        h = u / v
        pp = {
            c: (f * r**2 - g * (2 * r / v) + k * (1 / v**2))
            for c, (f, g, k, _, _) in F.items()
        }
        hh = {
            c: f * r**2 - g * (2 * r / v) + k * (1 / v**2)
            for c, (_, _, f, g, k) in F.items()
        }
        part = A(0)
        correction = A(0)
        for z, mass in ztable:
            t = b - h * z
            c = round(float(t))
            assert abs(t - c) < A(".5001")
            part += mass * pp[c](t - c)
            correction += mass * hh[c](t - c)
        res += coeff * (4 * u * v).log() * part
        heat += coeff * h * correction
    return [(q.mid().man_exp(), q.rad().man_exp()) for q in (res, heat)]


def main(polys, jobs=32):
    evaluate(polys)
    with get_context("fork").Pool(jobs) as pool:
        vals = pool.map(work, range(350), chunksize=1)
    tot = sum(A(*q) for q, _ in vals) + A(0, "1e-9")
    print("numerator", tot.str(12), "root derivative", (tot / fstar).str(12))
    loss = -tot / fstar
    assert A(".001599") < loss < A(".001601")
    # Independent bounds from check_beta_transition.py.
    diagonal = A(".0007979").union(A(".0007981"))
    slope = 1 / (1 + diagonal / loss)
    print("Transition slope for varying root parameter", slope.str(10))
    assert A(".667") < slope < A(".668")
    Vp = variance_derivative(star)
    H = (sum(A(*q) for _, q in vals) + A(0, "1e-9")) / fstar
    speed = A(".5303").union(A(".5305"))
    heat = -diagonal * Vp / speed
    remainder = diagonal - heat
    root = -loss - Vp * H
    deeper = remainder - root
    assert A("-.587266") < Vp < A("-.587264")
    assert A("-.001016") < H < A("-.001014")
    assert A(".000883") < heat < A(".000885")
    assert A("-.000087") < remainder < A("-.000085")
    assert A("-.002196") < root < A("-.002194")
    assert A(".002109") < deeper < A(".002111")
    assert A(".960") < deeper / (-root) < A(".963")
    for label, q in [
        ("Variance derivative", Vp),
        ("Split heat", H),
        ("Heat contribution", heat),
        ("Full residual", remainder),
        ("Root residual", root),
        ("Descendant residual", deeper),
    ]:
        print(label, q.str(12), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=16)
    jobs = parser.parse_args().jobs
    window.centers = centers
    window.grids()
    with get_context("fork").Pool(jobs) as pool:
        data = pool.map(window.sample, range(window.count), chunksize=1)
    main(window.verify(data, polynomials_only=True), jobs)
