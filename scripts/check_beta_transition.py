"""Enclose the local loss of log-concavity for beta splits.

See notes/beta-transition.md for the derivation and all error bounds.
Only python-flint and the standard library are needed. Run with assertions.
"""

from argparse import ArgumentParser
from math import comb
from math import factorial as fac
from multiprocessing import get_context

from check_beta_matrix import raw_moments
from flint import acb as C
from flint import acb_mat as M
from flint import acb_poly as P
from flint import arb as A
from flint import arb_poly as Poly
from flint import ctx

work_prec = 640
kernel_error = "1e-100"
residual_goal = "1e-48"
ctx.prec = work_prec
N = 82
end = 290
count = 104
xstar = A("5.622817253485")
h = A(1) / 10
c = A(48)
d = c * h
I = C(0, 1)
shift = 3
J = 160
K = 172


def initialize(alpha):
    global ms, a, mu, beta, D
    ms = raw_moments(alpha, J)
    ctx.prec = work_prec
    a = A(alpha)
    mu = (2 * a + 1).digamma() - (a + 1).digamma()
    beta = a.gamma() ** 2 / (2 * a).gamma()
    ms = [m * (12 / a) ** j for j, m in enumerate(ms)]
    D = [(I * h) ** j * ms[j] / F[j] for j in range(J)]


F = [fac(j) for j in range(2 * N + J + K + 1)]


def pack(arr):
    return [
        (
            z.real.mid().man_exp(),
            z.real.rad().man_exp(),
            z.imag.mid().man_exp(),
            z.imag.rad().man_exp(),
        )
        for z in arr
    ]


def unpack(arr):
    return [C(A(l, m), A(j, k)) for l, m, j, k in arr]


def ab(z):
    return abs(z).upper()


def center(p):
    return P([z.mid() for z in p])


def kernel(z):
    """Moments of the exact first cell up to the given node."""
    s = [A(0)] * (N + J + K)
    inv = [1 / (a + l) for l in range(len(s))]
    r = [C(0)] * (N + J)
    p = A(1)
    t = C(1)
    v = z.log() - shift
    for l in range(K):
        for j in range(l, len(s)):
            s[j] = p - s[j] * inv[j]
            if j - l < len(r):
                r[j - l] += t * s[j] * inv[j]
        p *= v / (l + 1)
        t *= I * d * z
    E = A(0, kernel_error)
    u = z**a
    for j in range(len(r)):
        r[j] = u * r[j] + C(E, E)
        u *= z
    return [sum(r[j + i] * D[j] for j in range(J)) + C(E, E) for i in range(N)]


def row(z, mom):
    p = [C(1)]
    for j in range(1, N):
        p.append(p[-1] * z)
    return [
        sum((-1) ** j * comb(k, j) * p[k - j] * mom[j] for j in range(k + 1))
        for k in range(N)
    ]


nodes = [(1 + (A(2 * j + 1) / (2 * N)).cos_pi()) / 2 for j in range(N)]


def rows(j):
    z = nodes[j]
    m = mm[j]
    return row(z, m) + row(z + 1, [x - y for x, y in zip(mm[-1], m)])


def fact(p):
    return P([x * F[j] for j, x in enumerate(p)])


def raw(p):
    return P([C(0)] + [x / F[j + 1] for j, x in enumerate(p)])


def interpolation(n):
    R = A("1.35") if n == 1 else A("2.28") if n == 2 else A(3)
    center = n + A(1) / 2
    rho = 2 * R + (4 * R**2 - 1).sqrt()
    H = max(ab((center - R).log() - shift), ab((center + R).log() - shift + 1))
    bound = (center + R) ** (a - 1) * (d * R * H).exp() * 10
    err = 2 * R / (R - A(".5")) * bound / (rho**N - rho ** (-N))
    return err + 7 * (n + 1) ** (a - 1) * (h / 2) ** 80 * ms[80] / F[80]


def prep():
    global mm, U, V, T, TI, MT
    assert sum(ms[2 * j].sqrt() * (3 * h) ** j / F[j] for j in range(80)) < 10
    assert (d * shift) ** K / F[K] < A(kernel_error) and ms[J] * h**J / F[J] < A(
        kernel_error
    )
    mm = [kernel(z) for z in nodes + [A(1)]]
    rr = [rows(j) for j in range(N)]
    U = M([r[:N] for r in rr])
    V = M([r[N:] for r in rr])
    T = [[C(z) ** j for j in range(N)] for z in nodes]
    MT = M(T)
    TI = MT.inv().mid()


def go():
    """Propose polynomials, then check them by residuals and interpolation."""
    fwd = [None]
    back = [None]
    ps = [None]
    es = [A(0)]
    bs = [A(1)]
    flip = P([1, -1])
    for n in range(1, end):
        if n <= 3:
            vals = []
            for x in nodes:
                z = n + x
                vals.append(
                    z ** (a - 1) * (I * d * z * (z.log() - shift)).exp() * P(D)(z)
                )
            p = center(
                P.interpolate([C(z) for z in nodes], vals, algorithm="barycentric")
            )
            eps = (
                max(ab(p(x) - v) for x, v in zip(nodes, vals))
                + (n + 1) ** (a - 1) * ((n + 1) * h) ** J * ms[J] / F[J]
            )
        else:

            def conv(arr, m):
                return raw(
                    sum(
                        (2 if 2 * j < m else 1) * (arr[j] * arr[m - j])
                        for j in range(1, m // 2 + 1)
                    )
                )

            inner = conv(fwd, n) + conv(back, n - 1)(flip)
            rhs = M(N, 1, [inner(x) for x in nodes]) + 2 * V * M(
                N, 1, [ps[-1][k] for k in range(N)]
            )
            diag = [beta * (n + x) ** a * (-I * d * mu * (n + x)).exp() for x in nodes]
            inv = [1 / z for z in diag]
            sol = M(N, 1, [0] * N)

            def update(b, inv=inv):
                return M(N, 1, [l * x for l, x in zip(inv, b.entries())])

            for _ in range(55):
                v = rhs + 2 * U * sol
                sol = (TI * update(v)).mid()
                rhs2 = rhs + 2 * U * sol
                eps = max(
                    ab(p1 * z - p2)
                    for p1, z, p2 in zip((MT * sol).entries(), diag, rhs2.entries())
                ) / (beta * n**a)
                if eps < A(residual_goal) * n ** (a - 1):
                    break
            p = P(sol.entries())
        R = interpolation(n) + 6 * eps
        if n > 3:
            R += (
                6
                / (beta * n**a)
                * sum(
                    (2 * bb + es[j]) * es[n - 1 - j].max(es[n - j] if j else A(0))
                    for j, bb in enumerate(bs)
                )
            )
            den = 1 - 12 / (a * beta * n**a)
            assert den > 0
            R /= den
        R = R.upper()
        bnd = max(
            sum(ab(z) for z in p(P([A(2 * i + 1) / 8, A(1) / 8]))).upper()
            for i in range(4)
        )
        bs.append(bnd)
        es.append(R)
        fwd.append(fact(p))
        back.append(fact(p(flip)))
        ps.append(p)
        assert R < 1
    return ps, es, bs


def integrals(ps, es, bs):
    """Bound the characteristic function and invert on [0, 29]."""
    bound = A(1)
    small = A(0)
    vals = [A(0)] * 9
    g = [A.legendre_p_root(32, j, weight=True) for j in range(32)]
    p0 = P(D)
    for n in range(end):
        er = es[n] / n ** (a - 1) if n else ms[J] * h**J / F[J]
        b = (bs[n] / n ** (a - 1) + er).min(A(1)) if n else A(1)
        bound = bound.max(b * (A("2.04") * (n + 1) * h).exp())
        if n >= 43:
            small = small.max(b)
        for r, w in g:
            u = (1 + r) / 2
            z = n + u
            t = h * z
            phi = (
                p0(u)
                if not n
                else ps[n](u) * (-I * d * z * (z.log() - shift)).exp() / z ** (a - 1)
            )
            val = phi * (-I * t * xstar).exp() * w * h / 2
            for k in range(len(vals)):
                vals[k] += val.real
                val *= -I * t
        for k in range(len(vals)):
            vals[k] += A(0, er * h * ((n + 1) * h) ** k)
    for k in range(len(vals)):
        vals[k] += A(
            0, 2 * 29 ** (k + 1) * (h / 2) ** 54 * 2**53 * (ms[54] + xstar**54) / F[54]
        )
    return [bound.upper(), small.upper()] + vals


def sample(i):
    ctx.prec = 3000
    alpha = A(99) / 8 + A(3) / 8 * (A(2 * i + 1) / (2 * count)).cos_pi()
    initialize(alpha)
    prep()
    return pack([C(q) for q in integrals(*go())])


L = 29
b = A("2.04")
B = 240
H = 8000000
q = A(".015")
bad = A(".002")


def weights(*, derivative=True):
    """Bounds uniform in the parameter, including the omitted Fourier tail."""
    assert (1 + A(1) / 11**2).sqrt() < A("1.0042")
    assert 12 / A("11.25") ** 2 < A(".095")
    assert 2 * A(".15") ** 12 * fac(25) / fac(12) ** 2 / 12 < bad
    for t in (A(".08"), A(29)):
        w = A(".34") * t * A(2).log()
        assert (
            A("1.0042").log()
            + A(".095") * t
            + A(".68") / 160
            - w
            - (1 - w / 11).log() / 2
            < 0
        )
    assert A(".34") * 29 * A(4641).log() < 84
    assert 5 * A(84).exp() / 5**count < A("1e-34")
    assert 6 * 36 + A("1e-34") * (b * 29).exp() < B
    assert 6 * A(".0022") + A("1e-34") < q
    assert 6 * 36 * (count - 1) ** 2 * 8 / 3 + A("1e-29") * (b * 29).exp() < H

    def base(k):
        return (-b * L).exp() * L**k / (b - A(k) / L)

    T = [B**2 * base(k) / (1 - 2 ** (k + 1) * (q + bad)) for k in range(5)]
    if not derivative:
        print("Fourier tails", *[v.str(6) for v in T])
        return T, None
    S = []
    for k in range(3):
        den = 1 - 2 ** (k + 1) * (q + bad) - 22 * q
        assert den > 0
        S.append(
            (
                (10 * B**2 + 2 * B * H) * base(k)
                + B**2 * base(k + 1)
                + 2 ** (k + 1) * (10 + H) * T[k]
                + 2 ** (k + 2) * T[k + 1]
            )
            / den
        )
    print("Fourier tails", *[v.str(6) for v in T])
    print("Tail Lipschitz bounds", *[v.str(6) for v in S])
    return T, S


def interpolants(data):
    """Polynomials and errors for the truncated integrals and their derivatives."""
    ctx.prec = 384
    vals = [[z.real for z in unpack(r)] for r in data]
    assert all(row[0] < 36 and row[1] < A(".0022") for row in vals)
    M0 = max(row[0].upper() for row in vals)
    print(
        "Maximum sample bounds", M0.str(9), max(row[1].upper() for row in vals).str(9)
    )
    transform = [
        [
            ((A(2 * j + 1) * i) / (2 * count)).cos_pi() * (2 if i else 1) / count
            for j in range(count)
        ]
        for i in range(count)
    ]
    basis = [Poly([1]), Poly([0, 1])]
    for i in range(2, 26):
        basis.append(2 * basis[1] * basis[i - 1] - basis[i - 2])
    result = []
    for k in range(9):
        co = [sum(v * row[k + 2] for v, row in zip(line, vals)) for line in transform]
        # Charge radii before the change of basis to avoid amplifying them.
        p = sum(v.mid() * t for v, t in zip(co, basis))
        co[:26] = [v.rad() for v in co[:26]]
        err = sum(ab(v) for v in co) + A("1e-34") * L ** (k + 1)
        de = sum(ab(v) * i * i for i, v in enumerate(co)) * 8 / 3 + A("1e-29") * L ** (
            k + 1
        )
        result.append((p, A(0, err), p.derivative() * (A(8) / 3), A(0, de)))
    return result


def verify(data):
    """Check the curvature determinant and its derivatives on real boxes."""
    T, S = weights()
    polys = interpolants(data)

    def evals(alpha, y, *, density=False):
        u = (alpha * 8 - 99) / 3
        d = [p(u) + e for p, e, r, s in polys]
        da = [r(u) + s for p, e, r, s in polys]

        def val(j, arr, bnd, tail):
            value = A(0)
            for k in range(8, j - 1, -1):
                value = value * y + arr[k] / F[k - j]
            return value + A(0, tail + bnd * F[9] / b**10 * ab(y) ** (9 - j) / F[9 - j])

        f, g, m, n, r = [val(j, d, B, T[j]) for j in range(5)]
        fa, ga, ma = [val(j, da, H, S[j]) for j in range(3)]
        assert f > 0
        if density:
            return f
        return f * m - g * g, f * n - g * m, f * r - m * m, fa * m + f * ma - 2 * g * ga

    lo = A("12.0094953987257")
    hi = A("12.0094953987259")
    print("alpha, D, Dx, Dxx, Da at xstar")
    for alpha in (A(12), lo, hi, A("12.02"), A("12.75")):
        print(alpha.str(19), *[v.str(12) for v in evals(alpha, A(0))])
    delta = A(".01")
    # The maximizer is interior throughout the narrow crossing bracket.
    slope = ab(evals(lo.union(hi), A(0))[1])
    print("Upper bound for absolute slope in bracket", slope.str(10))
    assert slope < A("2e-17")
    print("Distance of critical point from xstar is below 2e-11")
    bracket = lo.union(hi)
    mean_entropy = (2 * bracket + 1).digamma() - (bracket + 1).digamma()
    location = (xstar + A(0, "2e-11")) / (48 * mean_entropy)
    assert A("0.174120717390") < location < A("0.174120717393")
    print("Contact in original X scale", location.str(15))
    # At the double contact the heat derivative of D is half of D_xx.
    _, _, dxx, da = evals(bracket, A(0, "2e-11"))
    speed = -2 * da / dxx
    print("Local Gaussian variance derivative in the Z scale", speed.str(10))
    assert A("0.5303") < speed < A("0.5305")

    # Non-cancelling contribution to the integrated positive log curvature
    # in the entropy normalization. See notes/transition-singularities.md.
    contact_g = evals(bracket, A(0, "2e-11"), density=True)
    diagonal = da / contact_g**2
    print("Diagonal curvature derivative", diagonal.str(10))
    assert A("0.0007979") < diagonal < A("0.0007981")
    coefficient = 64 * diagonal * speed.sqrt()
    print("Pi times the contact density in the Z scale", contact_g.str(12))
    print("Local 3/2-power coefficient in the entropy scale", coefficient.str(10))
    assert A("0.037193") < coefficient < A("0.037195")

    def box(left, right, bottom, top, depth):
        alpha = left.union(right)
        y = bottom.union(top)
        _, _, dxx, da = evals(alpha, y)
        if A("3e-7") < da < A("1e-6") and -A("4e-6") < dxx < -A("1e-6"):
            return 1
        assert depth < 20, (alpha, y, dxx, da)
        if depth % 2:
            m = (left + right) / 2
            return box(left, m, bottom, top, depth + 1) + box(
                m, right, bottom, top, depth + 1
            )
        m = (bottom + top) / 2
        return box(left, right, bottom, m, depth + 1) + box(
            left, right, m, top, depth + 1
        )

    print("Local sign boxes", box(A(12), A("12.02"), -delta, delta, 0))
    for i in range(7500):
        alpha = A(12) + A(2 * i + 1) / 20000 + A(0, A(1) / 20000)
        assert evals(alpha, A(0))[3] > A("1e-7"), (i, evals(alpha, A(0))[3].str(6))
    D, Dx, _, _ = evals(lo, A(0))
    upper = (D + Dx**2 / (2 * A("1e-6"))).upper()
    lower = evals(hi, A(0))[0].lower()
    assert upper < 0 and lower > 0
    print("Upper bound for max D at left endpoint", upper.str(10))
    print("Lower bound for max D at right endpoint", lower.str(10))
    print("Passed local crossing and fixed-position parameter tests.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=20)
    with get_context("fork").Pool(parser.parse_args().jobs) as pool:
        data = pool.map(sample, range(count), chunksize=1)
    verify(data)
