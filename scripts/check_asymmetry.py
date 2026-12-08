"""Extra interval tests for the reflection results in notes/asymmetry.md."""

import argparse
import multiprocessing as mp
import os
import subprocess
import sys
import tempfile
from math import comb
from pathlib import Path

VERIFY = Path(__file__).resolve().parents[1] / "papers/shape/verify"
sys.dont_write_bytecode = True
sys.path.insert(0, str(VERIFY))
import roots as q
from flint import arb as A
from flint import arb_poly as AP


def build():
    """Regenerate the frequency panels with the original Paper 4 programs."""
    for name in ("gamma", "moments", "make", "disks"):
        subprocess.run(
            [
                "g++",
                "-O3",
                "-std=c++17",
                "-fopenmp",
                VERIFY / (name + ".cpp"),
                "-o",
                name,
                "-lflint",
                "-lgmp",
            ],
            check=True,
        )
    for command in (
        "./gamma 3600 18000 g3600",
        "./moments 3600 30000 b3600",
        "./make 3600 17900 g3600 b3600 m3600",
        "./disks 17300 m3600 4 240 2.8 d1",
    ):
        subprocess.run(command.split(), check=True)
    subprocess.run([sys.executable, "-B", VERIFY / "panels.py"], check=True)


def error(k):
    return A(0, A("1e-16") / A(120) ** (9 - k))


def log_numerators(d):
    # For g = pi*f, p[n] = g^n (log g)^(n), by differentiating g' = g (log g)'.
    g = d[0]
    p = [None]
    for n in range(1, len(d)):
        v = g ** (n - 1) * d[n]
        for k in range(1, n):
            v -= comb(n - 1, k - 1) * p[k] * d[n - k] * g ** (n - 1 - k)
        p.append(v)
    return p


def cell(j):
    # Same quadrature and local Taylor expansion as Paper 4, section 6.
    center = A(2 * j + 1) / 16
    degree, order = 72, 5
    moments = [q.C(0)] * (degree + order + 1)
    for y, w in q.nodes:
        term = w * (-q.I * y * center).exp()
        for k in range(len(moments)):
            moments[k] += term
            term *= y
    u = [(v * (-q.I) ** k).real for k, v in enumerate(moments)]
    d = [
        AP([u[k + i] / q.f[i] for i in range(degree + 1)]) + error(k)
        for k in range(order + 1)
    ]

    def check(a, b, depth=0):
        # Translate before multiplying to keep the steep left flank well conditioned.
        m = (a + b) / 2
        h = (a - m).union(b - m)
        p = log_numerators([v(AP([m, 1])) for v in d])
        if p[3](h) > 0 and p[4](h) < 0 and p[5](h) > 0:
            return 1
        if depth >= 24:
            raise ArithmeticError((j, str(center + m + h), [str(v(h)) for v in p[3:]]))
        return check(a, m, depth + 1) + check(m, b, depth + 1)

    return check(-A(1) / 16, A(1) / 16)


def derivatives(x, order=0):
    terms = [(w * (-q.I * y * x).exp(), -q.I * y) for y, w in q.nodes]
    return [sum((v * t**k).real for v, t in terms) + error(k) for k in range(order + 1)]


def cdf(x):
    assert abs(x) < 2
    return (
        A(1) / 2
        - (
            sum((w * (-q.I * y * x).exp()).imag / y for y, w in q.nodes)
            + A(0, A("1e-30"))
        )
        / A.pi()
    )


def bracket(name, fun, lo, hi):
    assert fun(A(lo)) < 0 < fun(A(hi)), name
    print(name, "in", (lo, hi), flush=True)


def points():
    assert min(y.lower() for y, w in q.nodes) > A("1e-4")
    assert 4 * 120 * 2 * A(6).exp() / 4**128 + 2 * 120 * A("1e-41") * 10**4 + A(
        "1e-18"
    ) / 120**10 < A("1e-30")
    bracket("Median", lambda x: cdf(x) - A(1) / 2, "-.09067376556", "-.09067376555")
    bracket(
        "Tail crossing", lambda x: 1 - cdf(x) - cdf(-x), ".61719622416", ".61719622417"
    )
    bracket(
        "Density crossing",
        lambda x: derivatives(x)[0] - derivatives(-x)[0],
        "1.02742801294",
        "1.02742801295",
    )
    bracket(
        "Left inflection",
        lambda x: -derivatives(x, 2)[2],
        "-.80864458613",
        "-.80864458612",
    )
    bracket(
        "Right inflection",
        lambda x: derivatives(x, 2)[2],
        ".28798206414",
        ".28798206415",
    )
    d = derivatives(-A(3) / 20, 6)
    l6 = log_numerators(d)[6] / d[0] ** 6
    assert 31 < l6 < 32, l6
    print("Sixth log derivative at -3/20", l6, flush=True)
    print("F(0)", cdf(A(0)), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--panels",
        type=Path,
        help="reuse a trusted Paper 4 directory containing m3600 and pan/",
    )
    parser.add_argument("--jobs", type=int, default=12)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        os.chdir(args.panels or tmp)
        if args.panels is None:
            build()
        q.prepare()
        with mp.get_context("fork").Pool(args.jobs) as pool:
            counts = pool.map_async(cell, range(-17, 72))
            points()
            print(
                "Verified log derivative signs + - + on [-17/8,9] in",
                sum(counts.get()),
                "subintervals.",
            )
