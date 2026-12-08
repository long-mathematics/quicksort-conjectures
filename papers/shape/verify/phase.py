"""Certify a nonconstant periodic factor from the first Möbius disk.
Run in the same temporary directory as the other checks, after disks.cpp
has put the degree-3600 expansion of exp(2.8z) psi(z) in d1.
The approximate Newton steps suggest polynomials. The proof uses only
the residual inequalities and rigorous quadrature remainder.
"""

from flint import arb as A, arb_poly as P, arb_series as S, arb_mat as M, ctx

ctx.prec = 300


def load(path):
    def val(line):
        a, b, c, d = [int(i, 16) for i in line.split()]
        assert (a or b == 0) and (c or d == 0) and c >= 0
        return A((a, b), (c, d))

    return P([val(l) for l in open(path)])


D = load("d1")
assert D.degree() == 3600


def base():
    h = A(1) / 32
    # u=(x-1)/2 in [-1,0]. Bound the polynomial tail at |x|=1
    # by the sum of the nonnegative terms at x=2.
    B = [A(0) for _ in range(65)]
    major = A(0)
    for j in range(-1600, 113):
        x = h * j
        r = x.exp()
        w = -244 * r / (1920 + 236 * r)
        assert abs(w) < 1
        R = A(28).exp() * abs(w) ** 3601 / (1 - abs(w))
        v = (D(w) + A(0, R)) * h * r * (r * (A("2.3") - 2 * x)).exp()
        assert v > 0
        major += v * r.exp()
        for i in range(len(B)):
            B[i] += v
            v *= r / (2 * (i + 1))
    assert major < 10
    # Strip quadrature + truncating the real mesh + degree-64 Taylor error
    assert 60 / ((16 * A.pi()).exp() - 1) + 8 * (-A(50)).exp() + (
        -A(132)
    ).exp() / 4 + A(10) / 2**65 < A("1e-18")
    return P(B)


def norm(p):
    return sum(map(abs, p))


def minp(p):
    return p[0] - sum(map(abs, list(p)[1:]))


def center(p):
    return P([v.mid() for v in p])


def init(W, n):
    ctx.cap = n + 1
    E = center(P(S(list(W)).log().coeffs()))
    assert minp(W) > A(".25")
    err = abs(E[0] - W[0].log()) + norm(E.derivative() * W - W.derivative()) / minp(W)
    # log conversion costs less than 1e-15, since the polynomial is >1/4.
    return E, err + A("1e-15")


def logerr(L, R):
    r = R.derivative()
    assert minp(r) > 0
    f = r.derivative() + (r - L.derivative() * 2) * r
    return abs((2 * r[0]).log() + R[0] - 2 * L[0]) + norm(f) / minp(r)


def step(L, n):
    # collocation at Chebyshev roots
    nodes = [(A(2 * j + 1) / (2 * n)).cos_pi().mid() for j in range(n)]
    x = [A(-1)] + nodes
    basis = [[t**i for i in range(n + 1)] for t in x]
    der = [[A(0)] + [i * a[i - 1] for i in range(1, n + 1)] for a in basis]
    y = [L(1)] + [2 * L(t) for t in nodes]
    R = center(L * 1.5 + P([L(1) - L(-1) * 3 / 2]))
    for it in range(12):
        p = R.derivative()
        dt = [p(t) for t in x]
        assert min(dt) > 0
        jac = M(
            [basis[0]]
            + [
                [a + b / d for a, b in zip(u, v)]
                for u, v, d in zip(basis[1:], der[1:], dt[1:])
            ]
        )
        f = [R(-1) - y[0]] + [
            R(t) + (2 * d).log() - z for t, d, z in zip(x[1:], dt[1:], y[1:])
        ]
        upd = jac.solve(M(n + 1, 1, f))
        R = center(R - P(upd.entries()))
        if max(map(abs, f)) < A("1e-30"):
            break
    return R


def run(n=28):
    W = base()
    E, e = init(W, n)
    for j in range(1, 48):
        R = step(E, n)
        err = logerr(E, R)
        # E is the previous interval. R covers u=j-1/2+x/2.
        # Adding/subtracting this constant to R gives comparison barriers.
        e = 2 * e + err + abs(E(1) - R(-1))
        E = R
    assert e / 2**46 < A("3e-15")

    def L(x):
        return E(x) + A(0, e)

    def wave(x):
        u = A("46.5") + A(x) / 2
        assert 4 * (L(x) - L(x - 0.5)) > 2
        assert 4 * (L(x + 0.5) - L(x)) < 2**48
        # 0 <= L(u)-L_infinity(u) <= (49+2)*log 2.
        return (L(x) + A(0, 51 * A(2).log())) / A(2) ** u

    a, b = wave(-0.5), wave(0.5)
    assert a > A(".34765103751") and a < A(".34765103752")
    assert b > A(".34765103627") and b < A(".34765103628")
    assert a - b > A("1.23e-9")
    # First Fourier coefficient of 2^{-u} L_infty(u), integrated on [46,47].
    from flint import acb as C, acb_poly as Q
    from math import factorial

    lam = C(A(2).log() / 2, A.pi())
    v = [C(1)]
    for k in range(1, 51):
        v.append(-lam * v[-1] / k)
    F = (Q(list(E)) * Q(v)).integral()
    alpha = (F(-1) - F(1)) / (2 * A(2) ** A("46.5"))
    error = (e + 51 * A(2).log() + 2 * norm(E) * abs(lam) ** 51 / factorial(51)) / 2**46
    alpha += C(A(0, error), A(0, error))
    print("First Fourier coefficient", alpha)
    assert abs(alpha) > A("4e-10")
    print("Normalized limiting log transform at 1/4 and 3/4", a, b)
    print("Nonconstant dyadic phase certified.")


if __name__ == "__main__":
    run()
