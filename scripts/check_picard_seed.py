"""Independent seed disk verification by polynomial Picard iteration and Arb.

See notes/picard-seed.md. P(x) approximates psi(x/4) for |x|<=1. The proposal stage is untrusted.
No moment identities or moment coefficients from the repository are used.
"""

from math import factorial

from flint import arb as A
from flint import arb_poly as P
from flint import ctx

ctx.prec = 250
r = A(1) / 4
degree = 55
K = 194
n = 46
J = 39


def kernel(u, weight):
    v = 1 - u
    z = r * (1 + 2 * (u * u.log() + v * v.log()))
    e = [weight]
    for j in range(1, J + 1):
        e.append(e[-1] * z / j)
    return P([0, u]), P([0, v]), P(e)


def propose():
    # Untrusted Picard projection on polynomial coefficients via tanh-sinh.
    step = A(1) / 23
    nodes = []
    for j in range(104):
        t = j * step
        s = A.pi() / 2 * t.sinh()
        u = 1 / (1 + (2 * s).exp())
        w = step * A.pi() / 4 * t.cosh() / s.cosh() ** 2
        nodes.append(kernel(u, w if j == 0 else 2 * w))
    p = P([1])
    for _ in range(338):
        t = sum((p(u) * p(v)).truncate(degree + 1) * e for u, v, e in nodes)
        q = P([1, 0] + [t[j].mid() for j in range(2, degree + 1)])
        p = q
    return p


def verify(p):
    # Complete normalized ball: |F(z)-1| <= 2 |z|^2 for |z|<=1/4.
    L = r.exp() * (A(2) / 3 + 2 * r**2 / 15)
    c = r.exp() * (2 * A(2).log() - 1) / 2
    assert 2 * L + c < 2
    B = sum(abs(a) for a in p.coeffs())
    assert p[0] == 1 and p[1] == 0 and B - 1 < 2 * r * r
    # Dyadic Gauss-Legendre, no interpolation in z. At each u node we
    # evaluate the whole polynomial, truncating only the exponential.
    gl = [A.legendre_p_root(n, k, weight=True) for k in range(n)]
    t = P([])
    for k in range(1, K + 1):
        a = A(2) ** (-k - 1)
        for x, w in gl:
            u, v, e = kernel(a * (3 + x) / 2, a * w)
            t += p(u) * p(v) * e
    defect = sum(abs(x) for x in (t - p).coeffs())
    endpoint = A(2) ** (-K) * B**2 * r.exp()
    # E_(9/2) scaled to [a,2a] lies in |u-1.5a|<1.25a.
    # Both u and 1-u have positive real part and modulus <= 1 there.
    # Thus |g| <= 1+4(1/e+pi/2) < 9. Chebyshev truncation before
    # degree 2n, GL exactness, positivity and symmetry give the bound.
    rho = A(9) / 2
    gl_error = 4 * B**2 * (9 * r).exp() * rho ** (-2 * n) / (1 - 1 / rho)
    exp_error = B**2 * r.exp() * r ** (J + 1) / factorial(J + 1)
    # The exact residual vanishes to order >=2 at the origin.
    # Apply maximum modulus to residual(z)/z^2, then contraction.
    err = (defect + endpoint + gl_error + exp_error) / (r * r * (1 - L))
    for name, v in (
        ("L", L),
        ("self map", 2 * L + c),
        ("B", B),
        ("defect", defect),
        ("endpoint", endpoint),
        ("Gauss", gl_error),
        ("Taylor", exp_error),
        ("seed", err),
    ):
        print(name, v.str(12))
    assert err < A("1.737e-56")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    p = propose()
    verify(p)
