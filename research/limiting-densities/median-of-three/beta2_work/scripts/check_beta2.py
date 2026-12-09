"""Compact curvature and unique global maximum for the Beta(2,2) path-length limit.

Run with Python and python-flint on Linux. The explicit fork context shares
the enclosures with worker processes. No external inputs are used.
"""

import multiprocessing as mp
from math import comb, factorial

from flint import (
    acb as C,
)
from flint import (
    acb_mat as M,
)
from flint import (
    acb_poly as P,
)
from flint import (
    arb as A,
)
from flint import (
    arb_poly as AP,
)
from flint import (
    arb_series as S,
)
from flint import (
    ctx,
)

ctx.prec = 670
N = 80
Y = 218
I = C(0, 1)
B = A(12) / 7
x = [(1 + (A(2 * j + 1) / (2 * N)).cos_pi()) / 2 for j in range(N)]
f = [factorial(i) for i in range(2 * N + 2)]


def moments(N, prec=2200):
    ctx.prec = prec
    ctx.cap = N + 1
    I = S([0, 1])
    mu = A(7) / 12
    F = [A(factorial(i)) for i in range(N + 5)]
    p = S([1])
    q = (-mu * I).exp() * (2 + I) * (3 + I)
    a = [A(1), 2 * (A("1.5") - A.const_euler())]
    b = [A(1), 1 - A.const_euler()]
    for n in range(1, N + 1):
        p *= n + 1 + I
        q *= n + 3 + I
        if n == 1:
            continue
        B = S(b)
        v = (p * B)[n]
        w = (q * B)[n]
        z = (6 * sum(a[k] * a[n - k] for k in range(1, n)) + 12 * v - w) / (
            F[n + 3] - 12 * F[n + 1]
        )
        b.append(z)
        a.append(v + F[n + 1] * z)
        if n % 100 == 0:
            print('Moment recurrence', n, z.rel_accuracy_bits(), flush=True)
    v = S(b) * (-(I + 2).lgamma()).exp()
    return [v[i] / mu**i for i in range(N + 1)]


def mgf_check():
    # E (e^{t C−4t²u(1−u)})−1. For |t|≤1/8, use second order Taylor, C² mean < .05.
    u = [A(j) / 512 for j in range(257)]

    def H(v):
        return -(v * v.log() + (1 - v) * (1 - v).log()) if v > 0 else A(0)

    c = [1 - 12 * H(v) / 7 for v in u]
    w = [v * v * (3 - 2 * v) for v in u]
    pairs = [
        (x * (1 - x), c[j].union(c[j + 1]), 2 * (w[j + 1] - w[j]))
        for j, x in enumerate(u[:-1])
    ]
    assert sum(p * q * q for x, q, p in pairs) < A(".05")
    for i in range(8, 256):
        y = A(i) / 64
        for eps in [-1, 1]:
            t = eps * y.union(y + 1 / A(64))
            z = sum((t * q - 4 * y * y * x).exp() * p for x, q, p in pairs)
            assert z < 1


def center(p):
    return P([c.mid() for c in p])


def ab(c):
    assert c.is_finite()
    return abs(c).upper()


def kernel(z):
    # moments ∫₀^z u^(r+1) exp(i B u log u) du

    L = 120
    J = 255
    a = mm[:J]
    powers = [C(1)]
    for j in range(1, J):
        powers.append(powers[-1] * I)
    s = [A(0)] * (J + N + L + 2)
    recip = [A(1) / k for k in range(1, len(s) + 1)]
    t = C(1)
    p = A(1)
    v = z.log()
    r = [C(0)] * (N + J)
    for l in range(L):
        for j in range(l, N + J + L + 1):
            s[j] = p - s[j] * recip[j]
            if j - l < len(r):
                r[j - l] += t * s[j] * recip[j]
        p *= v / (l + 1)
        t *= B * I * z
    E = A(0, A("1e-180"))
    h = z
    for j in range(len(r)):
        r[j] = h * r[j] + C(E, E)
        h *= z
    R = [C(0)] * N
    # Tail of the phase-corrected transform via the radius-four disk.
    for j in range(J):
        b = powers[j] * a[j]
        for k in range(N):
            R[k] += b * r[k + j + 1]
    return [l + C(A(0, A("1e-125")), A(0, A("1e-125"))) for l in R]


def pair(u):
    return tuple(map(int, u.man_exp()))


def serial(u):
    return pair(u.mid()), pair(u.rad())


def pack(v):
    output = [(serial(z.real), serial(z.imag)) for z in v]
    assert all(b.contains(a) for a, b in zip(v, unpack(output)))
    return output


def unpack(v):
    return [C(A(*a), A(*b)) for a, b in v]


def kernel_worker(i):
    return pack(kernel(x[i] if i < N else A(1)))


def shiftrow(z, mom):
    # integral (z-u)^k F(u) du
    p = [C(1)]
    for i in range(1, N):
        p.append(p[-1] * z)
    return [
        sum((-1) ** j * comb(k, j) * p[k - j] * mom[j] for j in range(k + 1))
        for k in range(N)
    ]


def first(n):
    ms = P(mm[:260])
    v = []
    for z in x:
        y = n + z
        rem = A(0, A(32).exp() * 2 / 2**260)
        v.append(y * (ms(I * y) + C(rem, rem)) * (B * I * y * y.log()).exp())
    p = center(P.interpolate([C(z) for z in x], v, algorithm="barycentric"))
    return pack(p), serial(max(ab(p(z) - w) for z, w in zip(x, v)))


def fact(p):
    return P([c * f[j] for j, c in enumerate(p)])


def raw(p):
    return P([C(0)] + [c / f[j + 1] for j, c in enumerate(p)])


def calc():

    assert 2 * (1 + sum(A(1) / k for k in range(1, N)) / A.pi()) + A(".4") < 6
    assert (A(2) / A(1).exp()) ** 120 / f[120] < A("1e-180")
    assert A(32).exp() * 4 / 3 / 4**255 < A("1e-125")

    with mp.get_context("fork").Pool(12) as pool:
        kk = [unpack(v) for v in pool.imap(kernel_worker, range(N + 1))]
        F0 = [(P(unpack(v)), A(*e)) for v, e in pool.imap(first, range(1, 2))]

    U = M([shiftrow(z, k) for z, k in zip(x, kk)])
    V = M([shiftrow(z + 1, [b - a for a, b in zip(k, kk[-1])]) for z, k in zip(x, kk)])
    T = M([[C(z) ** j for j in range(N)] for z in x])
    r = P([1, -1])
    P0 = [None]
    P1 = [None]
    polys = [None]
    err = [A(0)]
    bounds = [A(1)]
    Lgr = [P([1]), P([-1, 2])]
    for k in range(2, N):
        Lgr.append(2 * Lgr[1] * Lgr[-1] - Lgr[-2])
    Tinv = M([[Lgr[j][i] for j in range(N)] for i in range(N)]) * M(
        [
            [
                ((A(2 * i + 1) * j / (2 * N)).cos_pi()) * (2 if j else 1) / N
                for i in range(N)
            ]
            for j in range(N)
        ]
    )

    for n in range(1, Y):
        if n < 2:
            p, eps = F0[n - 1]
        else:
            # ∫ F*F: full cells whose indices sum to n, or n-1
            def conv(k, l):
                if l < 2:
                    return P([0])
                return raw(
                    sum(
                        (2 if 2 * j < l else 1) * (k[j] * k[l - j])
                        for j in range(1, l // 2 + 1)
                    )
                )

            interior = conv(P0, n) + conv(P1, n - 1)(r)
            rhs = M(N, 1, [interior(z) for z in x]) + 2 * V * M(
                N, 1, [polys[-1][k] for k in range(N)]
            )
            W = (
                M(
                    [
                        [(n + z) ** 2 / 6 * (-I * (n + z)).exp() * w for w in row]
                        for z, row in zip(x, T.tolist())
                    ]
                )
                - 2 * U
            )
            sol = W.mid().solve(rhs.mid()).mid()
            p = P(sol.entries())
            eps = max(ab(z) for z in (W * sol - rhs).entries()) * 6 / n**2
        eps += sum(ab(t - t.mid()) for t in p)
        p = center(p)
        P0.append(fact(p))
        P1.append(fact(p(r)))
        polys.append(p)
        R = A("1.48") if n == 1 else A("2.45")
        rho = 2 * R + (4 * R**2 - 1).sqrt()
        end = n + 3
        e = (
            2
            * R
            / (R - A(".5"))
            * end
            * (2 * R**2 + B * R * (1 + A(end).log())).exp()
            / (rho**N - rho ** (-N))
        )
        if n == 1:
            errn = e + 6 * eps
        else:
            previous = (
                6
                / A(n) ** 2
                * sum(
                    (2 * b + err[j]) * err[n - 1 - j].max(err[n - j] if j else A(0))
                    for j, b in enumerate(bounds)
                )
            )
            if n < 8:
                # W (T-inverse) gives the linear system in nodal values.
                Yinv = (W * Tinv).inv()
                inv = (
                    max(sum(abs(w) for w in row).upper() for row in Yinv.tolist())
                    * A(n + 1) ** 2
                    / 6
                )
                errn = e + 6 * inv * (eps + previous + 6 * e / n**2)
                assert inv < 3
            else:
                errn = (e + 6 * (eps + previous)) / (1 - A(36) / n**2)
        err.append(errn.upper())
        norm = sum(abs(z) for z in p(P([0.5, 0.5]))) + err[-1]
        bounds.append(norm.min(A(n + 1)))

        assert errn < A("1e-37")
        assert len(p) == N
    print(
        "Certified all",
        Y - 1,
        "polynomials with uniform error below 1e-37.",
        flush=True,
    )
    return polys


NQ = 56
K = 112


def prepare(L, polys):
    global nodes, E, LIM
    LIM = A(L)
    G = [A.legendre_p_root(NQ, j, weight=True) for j in range(NQ)]
    poly0 = P(mm[:160])
    err = A("1e-37")
    bounds = [A(1)]
    nodes = []
    for n in range(L):
        if n:
            p = polys[n]
            norm = sum(abs(z) for z in p(P([0.5, 0.5]))) + err
            bounds.append(norm.min(A(n + 1)))
        for r, w in G:
            t = (r + 1) / 2
            y = n + t
            val = p(t) * (-B * I * y * y.log()).exp() / y if n else poly0(I * y)
            nodes.append((y, val * w / 2))
    S = sum(bounds)
    inner = sum(
        bounds[i] * bounds[j] for i in range(L) for j in range(max(0, L - i - 2), L)
    )
    tail = 12 * inner
    assert 6 * (inner + 2 * S * tail / L**2 + (tail / L**2) ** 2) < tail
    assert tail < A("3.1e-27") and (S + tail / L**2) / A.pi() < 27
    # for first cell 4-radius circle error e^32*4^-160 < 1e-37
    assert A(32).exp() * 4 / 3 / 4**160 < err
    analytic = 4 * L * (L + 2) ** 3 * A(32).exp() / 4 ** (2 * NQ)
    nodal = 2 * L**4 * err
    trunc = 2 * L**4 * (A(L) / 16) ** (K + 1) / f[K + 1]
    E = analytic + nodal + trunc + tail
    assert E < A("3.6e-27")
    print(
        "Scaled inversion error below 3.6e-27. Global derivative bound 27.", flush=True
    )


def outside_mass():
    """Integrate the quadrature sum over the certified spatial interval."""
    lo, hi = -A(5) / 4, A(87) / 8
    area = sum(
        (w * ((-I * y * lo).exp() - (-I * y * hi).exp()) / (I * y)).real
        for y, w in nodes
    )
    outside = 1 - (area + A(0, (hi - lo) * E / LIM**3)) / A.pi()
    print("Probability outside the curvature interval", outside.str(7), flush=True)
    assert A("4.0128e-25") < outside < A("4.013e-25")


def row(j):
    x0 = A(2 * j + 1) / 16
    order = 3
    terms = [C(0)] * (K + order + 1)
    for y, w in nodes:
        v = w * (-I * y * x0).exp()
        for k in range(len(terms)):
            terms[k] += v
            v *= y
    u = [(v * (-I) ** k).real for k, v in enumerate(terms)]

    d = [
        AP([u[k + i] / f[i] for i in range(K + 1)]) + A(0, E / LIM ** (3 - k))
        for k in range(4)
    ]

    def test(a, b, depth=0):
        m = (a + b) / 2
        h = (a - m).union(b - m)
        g, v, w, d3 = [r(AP([m, 1])) for r in d]
        p = g * w - v**2
        p3 = g * g * d3 - 3 * g * v * w + 2 * v**3
        if g(h) > 0 and p(h) < 0 and (j >= 79 or p3(h) > 0):
            return 1
        if depth >= 12:
            raise ArithmeticError(j, a, b)
        l = test(a, m, depth + 1)

        r = test(m, b, depth + 1)
        return l + r

    if j == -2:
        assert d[1](A("-.1525920397372382794") - x0) > 0
        assert d[1](A("-.1525920397372382792") - x0) < 0
    if j == -1:
        assert d[0](-A(1) / 16) > A("1.34") * A.pi()
    return test(-A(1) / 16, A(1) / 16)


def tails():
    poly = P(mm[:260])
    t = A("3.4")
    error = A(32).exp() * (t / 4) ** 260 / (1 - t / 4)
    for s, q in [(-t, A("1.25")), (t, A(2))]:
        assert (poly(s).real + error) * (-t * q).exp() < A("1.30") ** 2 / 54


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    mgf_check()
    mm = moments(275)
    ctx.prec = 670
    tails()
    polynomials = calc()
    ctx.prec = 300
    prepare(Y, polynomials)
    outside_mass()
    with mp.get_context("fork").Pool(16) as pool:
        rows = pool.map(row, range(-10, 87))
    print(
        "Verified log curvature < 0 on [-5/4,87/8] and third log derivative > 0 on [-5/4,79/8]."
    )
    print("Final subintervals", sum(rows))
    print("Global maximizer in (-0.1525920397372382794,-0.1525920397372382792).")

