from flint import arb as A, acb as C, acb_poly as P, acb_mat as M, ctx
from math import factorial, comb
from multiprocessing import Pool
from time import time
from pathlib import Path

ctx.prec = 640
N = 80
Y = 120
I = C(0, 1)
x = [(1 + (A(2 * j + 1) / (2 * N)).cos_pi()) / 2 for j in range(N)]
f = [factorial(i) for i in range(2 * N + 2)]


def coeff(name, n):
    out = []
    with open(name) as stream:
        for k in range(n):
            a, b, c, d = [int(z, 16) for z in next(stream).split()]
            assert c >= 0 and (a or not b) and (c or not d)
            out.append(A((a, b), (c, d)))
    return out


def center(p):
    return P([c.mid() for c in p])


def ab(c):
    assert c.is_finite()
    return abs(c).upper()


def kernel(z):
    # moments ∫₀^z u^r exp(2iu log u) du

    L = 120
    J = 260
    a = coeff("m3600", J)
    powers = [C(1)]
    for j in range(1, J):
        powers.append(powers[-1] * I)
    s = [A(0)] * (J + N + L + 1)
    recip = [A(1) / k for k in range(1, len(s) + 1)]
    t = C(1)
    p = A(1)
    v = z.log()
    r = [C(0)] * (N + J)
    for l in range(L):
        for j in range(l, N + J + L):
            s[j] = p - s[j] * recip[j]
            if j - l < len(r):
                r[j - l] += t * s[j] * recip[j]
        p *= v / (l + 1)
        t *= 2 * I * z
    E = A(0, A("1e-180"))
    h = z
    for j in range(len(r)):
        r[j] = h * r[j] + C(E, E)
        h *= z
    R = [C(0)] * N
    # tail beyond degree 259 bounded by exp(17)/4^260 * 4/3
    for j in range(J):
        b = powers[j] * a[j]
        for k in range(N):
            R[k] += b * r[k + j]
    return [l + C(A(0, A("1e-140")), A(0, A("1e-140"))) for l in R]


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
    dd = coeff("d1", 3601)
    rows = [P(dd[i : i + 20]) for i in range(0, 3601, 20)]

    def D(w):
        return sum(g(w) * w ** (20 * k) for k, g in enumerate(rows))

    v = []
    for z in x:
        y = n + z
        w = I * y * 244 / (1920 - 236 * I * y)
        assert abs(w) < A(".94")
        rem = A(0, A(28).exp() * abs(w) ** 3601 / (1 - abs(w)))
        v.append((D(w) + C(rem, rem)) * (I * y * (2 * y.log() - A("2.8"))).exp())
    p = center(P.interpolate([C(z) for z in x], v, algorithm="barycentric"))
    return pack(p), serial(max(ab(p(z) - w) for z, w in zip(x, v)))


def fact(p):
    return P([c * f[j] for j, c in enumerate(p)])


def raw(p):
    return P([C(0)] + [c / f[j + 1] for j, c in enumerate(p)])


def calc():
    Path("pan").mkdir(exist_ok=True)
    assert 2 * (1 + sum(A(1) / k for k in range(1, N)) / A.pi()) + A(".4") < 6
    for radius, endpoint, logbound, target in [
        (1.48, 3, 2, -51),
        (2.45, 5, 6, -65),
        (3, 123, 6, -62),
    ]:
        R = A(str(radius))
        rho = 2 * R + (4 * R**2 - 1).sqrt()
        assert (
            2
            * R
            / (R - 0.5)
            * (logbound + 2 * R * (1 + A(endpoint).log())).exp()
            / (rho**N - rho ** (-N))
            < A(10) ** target
        )
    assert (A(2) / A(1).exp()) ** 120 / f[120] < A("1e-180")
    assert A(17).exp() * 4 / 3 / 4**260 < A("1e-140")
    start = time()
    with Pool(20) as pool:
        kk = [unpack(v) for v in pool.imap(kernel_worker, range(N + 1))]
        F0 = [(P(unpack(v)), A(*e)) for v, e in pool.imap(first, range(1, 14))]
    print("initial", time() - start, flush=True)
    U = M([shiftrow(z, k) for z, k in zip(x, kk)])
    V = M([shiftrow(z + 1, [b - a for a, b in zip(k, kk[-1])]) for z, k in zip(x, kk)])
    T = M([[C(z) ** j for j in range(N)] for z in x])
    r = P([1, -1])
    P0 = [None]
    P1 = [None]
    polys = [None]
    err = [A(0)]
    bounds = [A(1)]
    for n in range(1, Y):
        if n < 14:
            p, eps = F0[n - 1]
        else:
            # ∫ F*F: full cells whose indices sum to n, or n-1
            def conv(k, l):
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
                        [(n + z) * (-I * (n + z)).exp() * w for w in row]
                        for z, row in zip(x, T.tolist())
                    ]
                )
                - 2 * U
            )
            sol = W.mid().solve(rhs.mid()).mid()
            p = P(sol.entries())
            eps = max(ab(z) for z in (W * sol - rhs).entries()) / n
        eps += sum(ab(t - t.mid()) for t in p)
        p = center(p)
        P0.append(fact(p))
        P1.append(fact(p(r)))
        polys.append(p)
        if n == 1:
            e = A("1e-51")
        elif n == 2:
            e = A("1e-65")
        else:
            e = A("1e-62")
        R = e + 6 * eps
        if n >= 14:
            # nodal error from previous panels. |F-Fhat| <=E, |F|<=B, |Fhat|<=B+E
            R += (
                A(6)
                / n
                * sum(
                    (2 * b + err[j]) * err[n - 1 - j].max(err[n - j] if j else A(0))
                    for j, b in enumerate(bounds)
                )
            )
            R /= 1 - A(12) / n
        err.append(R.upper())
        # h at the left endpoint majorizes the entire panel.
        bounds.append((1 + A(n * n) / 42) ** (-5))
        if n % 20 == 0:
            print("Certified through", n + 1, flush=True)
        if not R < A("1e-41"):
            raise ValueError(n, R)
        assert len(p) == N
        with open("pan/%03d" % n, "w") as fp:
            for val in p:
                print(*val.real.man_exp(), *val.imag.man_exp(), file=fp)
    print("All 119 polynomials have uniform error below 1e-41.")


if __name__ == "__main__":
    calc()
