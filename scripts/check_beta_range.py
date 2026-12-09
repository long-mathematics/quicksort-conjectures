"""Certify a log-concavity obstruction for every real beta parameter >= 35.

See notes/beta-range.md. The variable in the subdivision is 70/(2*alpha).
All numerical comparisons that establish the result use Arb enclosures.
"""

from functools import lru_cache
from math import factorial

from flint import arb as A
from flint import arb_poly as P
from flint import ctx

ctx.prec = 120
ORDER = 7
TERMS = 26
LOWER = A(5001) / 5000

# Coefficients of S(R)^l below degree TERMS and the sum of the omitted ones.
base = P([A(1) / ((k + 1) * (2 * k + 1)) for k in range(TERMS)])
coeff = [(base**l).coeffs()[:TERMS] for l in range(ORDER + 1)]
tail = [(2 * A(2).log()) ** l - sum(c) for l, c in enumerate(coeff)]


@lru_cache(None)
def even_coefficients(i, j):
    """Average the child terms indexed by (i, j) and (j, i)."""
    poly = P([1, 1]) ** i * P([1, -1]) ** j
    return [(d, c) for d, c in enumerate(poly.coeffs()[::2]) if not c.is_zero()]


def shifted_moments(w, *, even_moments=None):
    """Enclose shifted moments from the even split moments at w=1/(a+b)."""
    # q[j] = E[T^j], T = R/w. The recurrence is regular at w = 0.
    q = even_moments
    if q is None:
        q = [A(1)]
        for k in range(TERMS + ORDER):
            q.append(q[-1] * (2 * k + 1) / (1 + (2 * k + 1) * w))

    # raw[l,d] = E[G^l R^d]. Use Horner on the finite sum. The omitted
    # coefficients are nonnegative, so a symmetric error ball suffices.
    raw = {}
    for l in range(ORDER + 1):
        for d in range((ORDER - l) // 2 + 1):
            p = A(0, tail[l].upper()) * q[l + d + TERMS]
            for k in range(len(coeff[l]) - 1, -1, -1):
                p = p * w + q[l + d + k] * coeff[l][k]
            raw[l, d] = p * w**d

    e = [(-raw[1, 0]) ** l / factorial(l) for l in range(ORDER + 1)]
    # g[l,d] = E[(G-EG)^l R^d]/l!
    g = {
        (l, d): sum(e[l - i] * raw[i, d] / factorial(i) for i in range(l + 1))
        for l, d in raw
    }

    def mixed(i, j, l):
        return sum(c * g[l, d] for d, c in even_coefficients(i, j)) / 2 ** (i + j)

    m = [A(1), A(2)]
    for n in range(2, ORDER + 1):
        rhs = A(0)
        for i in range(n):
            for j in range(min(n - i, i) + 1):
                rhs += (2 if i != j else 1) * m[i] * m[j] * mixed(i, j, n - i - j)
        den = 1 - 2 * mixed(n, 0, 0)
        if not den > 0:
            return None
        m.append(rhs / den)
    return m


def verify(a, b, depth=0):
    m = shifted_moments(a.union(b) / 70)
    if (
        m is not None
        and all(m[j] > 0 for j in (5, 6, 7))
        and m[5] * m[7] > LOWER * m[6] ** 2
    ):
        return 1
    if depth >= 32:
        raise ArithmeticError((a, b, m))
    c = (a + b) / 2
    return verify(a, c, depth + 1) + verify(c, b, depth + 1)


if __name__ == "__main__":
    count = verify(A(0), A(1))
    print(f"Covered 0 <= 1/(2 alpha) <= 1/70 in {count} closed subintervals.")
    print("For Z = 4 alpha mu X + 2, m_5, m_6, m_7 > 0 and m_5 m_7 > 1.0002 m_6^2.")
    print("Log-concavity excluded for every real alpha >= 35.")
