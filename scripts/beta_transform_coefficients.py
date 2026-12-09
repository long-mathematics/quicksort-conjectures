"""Gamma recurrence in entropy units Y=mu X, for an arbitrary real beta parameter."""

from flint import arb as A
from flint import arb_series as S
from flint import ctx


def coefficients(alpha, order, bits):
    ctx.prec = bits
    ctx.cap = order + 1
    a = A(alpha)
    u = S([0, 1])
    mu = (2 * a + 1).digamma() - (a + 1).digamma()
    p = S([1])
    gamma1 = (a + u).lgamma() - a.lgamma()
    q = ((2 * a + u).lgamma() - (2 * a).lgamma() - gamma1 - mu * u).exp()
    # Each series p, q has initial constant exactly 1.
    b = [A(1), a.digamma()]
    Acoef = [A(1), (a + 1).digamma() * a]
    for n in range(1, order + 1):
        p *= a + n - 1 + u
        q *= 2 * a + n - 1 + u
        if n < 2:
            continue
        bn = S(b)
        v = (p * bn)[n]
        w = (q * bn)[n]
        mid = sum(Acoef[i] * Acoef[n - i] for i in range(1, n))
        const = q[0] - 2 * p[0]
        assert const > 0
        beta = (2 * v - w + mid) / const
        b.append(beta)
        Acoef.append(v + p[0] * beta)
    return list(S(b) * (-gamma1).exp())


def disk_polynomial(moments, right, left, shift):
    """Taylor polynomial of exp(shift*z) M(z) in w=z/(scale-p*z)."""
    from math import factorial

    from flint import arb_poly

    n = len(moments) - 1
    ctx.cap = n + 1
    scale = A(2 * right * left) / (right + left)
    p = A(left - right) / (right + left)
    scaled = S(moments) * S([0, shift]).exp()
    x = [A(0)]
    y = [A(1)]
    weight = A(1)
    for j in range(1, n + 1):
        weight *= scale
        if j > 1:
            weight /= j - 1
        x.append(scaled[j] * weight)
        y.append(y[-1] * (-p) / j)
    product = arb_poly(x) * arb_poly(y)
    return [A(1)] + [product[j] * factorial(j - 1) for j in range(1, n + 1)]
