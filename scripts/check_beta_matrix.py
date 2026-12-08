"""Verify polynomial obstructions to log-concavity for integer beta splits.

See notes/beta-matrix.md. Only python-flint is required. Solving a linear
system suggests the test polynomial. Its validity is checked from scratch
by bounding the quadratic forms at its exact dyadic coefficients.
"""

from math import factorial

from flint import arb as A
from flint import arb_mat as Mat
from flint import arb_poly as Poly
from flint import arb_series as Series
from flint import ctx


def raw_moments(alpha, order):
    """Moments of Z = 4 alpha mu X, using the beta integral recurrence."""
    ctx.prec = max(700, 13 * order)
    ctx.cap = order + 1
    a = A(alpha)
    mu = (2 * a + 1).digamma() - (a + 1).digamma()
    B = (Series([a, 1]).lgamma() - a.lgamma()).exp()
    C = ((2 * a).lgamma() - Series([2 * a, 1]).lgamma()).exp()
    D = Series([0, -mu]).exp()
    m = [A(1), A(0)]
    fac = [A(factorial(k)) for k in range(order + 1)]
    polys = [Poly([1])]
    for n in range(1, order + 1):
        B *= Series([a + n - 1, 1])
        C /= Series([2 * a + n - 1, 1])
        v = B * Series(m)
        q = Poly([v[n - r] / fac[r] for r in range(n + 1)])
        if n >= 2:
            # m[n] is temporarily zero. Pair the i and n-i contributions.
            total = 2 * q
            for i in range(1, (n + 1) // 2):
                total += 2 * polys[i] * polys[n - i]
            if n % 2 == 0:
                total += polys[n // 2] ** 2
            rhs = sum(total[k] * C[k] * fac[k] for k in range(n + 1))
            lhs = sum(m[k] * D[n - k] for k in range(n))
            gap = 1 - 2 * B[0] * C[0]
            assert gap > 0
            m.append((rhs - lhs) / gap)
            q += B[0] * m[n]
        polys.append(q)
    return [u * fac[k] * (4 * a) ** k for k, u in enumerate(m)]


def certificate(alpha, degree, slope):
    m = raw_moments(alpha, 2 * degree + 1)
    indices = range(degree + 1)

    def hankel(entry):
        row = [entry(k) for k in range(2 * degree + 1)]
        return Mat([[row[i + j] for j in indices] for i in indices])

    G = hankel(lambda k: m[k])
    X = hankel(lambda k: m[k + 1])
    D = hankel(lambda k: k * m[k - 1] if k else A(0))
    R = hankel(lambda k: (k + 1) * m[k])
    center = A("5.75") if alpha == 13 else A(6)
    pencil = R - center * D - (A(slope) / 1000) * (X - center * G)
    suggested = pencil.solve(Mat([[m[i]] for i in indices]))
    v = Mat([[suggested[i, 0].mid()] for i in indices])
    # Any finite vector is allowed. No property of the linear solve is used.
    assert all(v[i, 0].is_finite() and v[i, 0].is_exact() for i in indices)
    g, x, d, r = [(v.transpose() * H * v)[0, 0] for H in (G, X, D, R)]
    assert g > 0
    value = (g * r - x * d) / g**2
    assert value < A("-0.00002"), (alpha, degree, value)
    print(f"{alpha:5d}  {degree:6d}  {slope:5d}  {value.str(12)}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    print("alpha  degree  1000s  normalized test value")
    slopes = (
        624,
        621,
        619,
        616,
        613,
        610,
        609,
        607,
        605,
        609,
        606,
        600,
        596,
        594,
        592,
        591,
        593,
        589,
        587,
        587,
        590,
        588,
        586,
    )
    for a, slope in enumerate(slopes, 13):
        degree = {13: 70, 14: 40, 15: 30}.get(a, 24 if a < 20 else 17)
        certificate(a, degree, slope)
    print("All 23 inequalities are strictly negative.")
