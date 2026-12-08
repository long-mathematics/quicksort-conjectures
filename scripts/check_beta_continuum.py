"""Verify failure of log-concavity on closed intervals of real beta parameters.

Run on a system with fork and python-flint. See notes/beta-continuum.md for
the analytic moment bound and the uniform interpolation error.
"""

from argparse import ArgumentParser
from math import factorial
from multiprocessing import get_context

from check_beta_matrix import raw_moments
from flint import arb as A
from flint import arb_mat as Mat
from flint import arb_poly as Poly
from flint import ctx


def witness(alpha, degree, slope, location):
    """Propose a polynomial P, fix its dyadic coefficients, return P^2."""
    m = raw_moments(alpha, 2 * degree + 1)
    indices = range(degree + 1)
    c, s = A(location), A(slope) / 100_000
    row = [
        (k + 1) * m[k] - c * k * m[k - 1] - s * (m[k + 1] - c * m[k])
        for k in range(2 * degree + 1)
    ]
    pencil = Mat([[row[i + j] for j in indices] for i in indices])
    proposal = pencil.solve(Mat([[m[i]] for i in indices]))
    v = [proposal[i, 0].mid() for i in indices]
    assert all(x.is_finite() and x.is_exact() for x in v) and v[-1] != 0
    return (Poly(v) ** 2).coeffs()


def forms(m, v):
    """Evaluate g, x, d, r at the supplied moment enclosures."""
    g = sum(t * m[j] for j, t in enumerate(v))
    x = sum(t * m[j + 1] for j, t in enumerate(v))
    d = sum(j * v[j] * m[j - 1] for j in range(1, len(v)))
    r = sum((j + 1) * t * m[j] for j, t in enumerate(v))
    return g, x, d, r


def sample(j):
    # Panel data are inherited across fork. Serialize dyadic endpoints of
    # the midpoint and radius separately, without decimal conversions.
    t = (A(2 * j + 1) / (2 * N)).cos_pi()
    m = raw_moments(center + width * t, len(v))
    return [(x.mid().man_exp(), x.rad().man_exp()) for x in forms(m, v)]


def mul(a, b):
    """Multiply in the Chebyshev basis using 2 T_i T_j = T_(i+j) + T_|i-j|."""
    c = [A(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            z = x * y / 2
            c[i + j] += z
            c[abs(i - j)] += z
    return c


def prove(c, error):
    # Keep the first 32 Chebyshev terms and bound the rest on [-1,1].
    error += sum(abs(x) for x in c[32:])
    u = Poly([1])
    t = Poly([0, 1])
    p = c[0] * u
    for x in c[1:32]:
        p += x * t
        u, t = t, Poly([0, 2]) * t - u

    def visit(a, b, depth):
        q = p(a.union(b)) + error
        if q < 0:
            return 1
        if depth >= 20:
            raise ArithmeticError((a, b, q))
        m = (a + b) / 2
        return visit(a, m, depth + 1) + visit(m, b, depth + 1)

    return visit(A(-1), A(1), 0)


def panel(lo, hi, alpha, degree, slope, location, rho, jobs):
    global v, N, center, width
    v = witness(alpha, degree, slope, location)
    M = sum(abs(t) * factorial(j + 1) * 32 ** (j + 1) for j, t in enumerate(v))
    center = (A(lo) + A(hi)) / 2
    width = (A(hi) - A(lo)) / 2
    rho = A(rho)
    assert rho > 1 and width > 0 and width * (rho + 1 / rho) < center and center >= 12
    N = 1
    while not 4 * M * rho ** (-N) / (1 - 1 / rho) < A("1e-20"):
        N += 1
    err = 4 * M * rho ** (-N) / (1 - 1 / rho)
    with get_context("fork").Pool(jobs) as pool:
        rows = pool.map(sample, range(N), chunksize=1)
    ctx.prec = 512
    samples = Mat([[A(m, r) for m, r in row] for row in rows])
    table = [(A(k) / (2 * N)).cos_pi() for k in range(4 * N)]
    transform = Mat(
        [
            [table[(k * (2 * j + 1)) % (4 * N)] * (2 if k else 1) / N for j in range(N)]
            for k in range(N)
        ]
    )
    g, x, d, r = [list(col) for col in zip(*(transform * samples).tolist())]
    error = err * (2 * err + sum(abs(z) for z in g + x + d + r))
    h = [i - j for i, j in zip(mul(g, r), mul(x, d))]
    cells = prove(h, error)
    print(
        f"[{lo}, {hi}]  degree {degree}  nodes {N}  sign intervals {cells}", flush=True
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=20)
    jobs = parser.parse_args().jobs
    panel(17, 35, 20, 17, 60700, 6, "2.25", jobs)
    panel(16, 17, 16, 24, 61600, 6, 25, jobs)
    panel(14, 16, 14, 40, 62100, 6, 14, jobs)
    panel(13, 14, 13, 70, 62400, "5.75", 26, jobs)
    panel("12.75", 13, "12.75", 90, 62480, "5.74", 100, jobs)
    print("Every interval has a strict negative log-concavity test value.")
