"""Certify the sign of the twelfth QuickSort cumulant by rational arithmetic.

Run with Python 3.9+. See notes/limit-law.md for the derivation.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial

N = 12


@lru_cache(None)
def poly(n):
    """Coefficients of product_{j=1}^n (j + 2a), in ascending order."""
    if not n:
        return (1,)
    old = poly(n - 1)
    return tuple(n * x + 2 * y for x, y in zip(old + (0,), (0,) + old))


@lru_cache(None)
def inv(n, k):
    """Coefficient of a^k in 1 / product_{j=1}^n (j + 2a)."""
    if not k:
        return Q(1, factorial(n))
    return -sum(poly(n)[j] * inv(n, k - j) for j in range(1, min(k, n) + 1)) / factorial(n)


def kernel(i, j, p, q):
    """Coefficient of a^p b^q in the rational beta-integral kernel."""
    n = i + j + p + q + 1
    return sum(poly(i + p)[p - r] * poly(j + q)[q - s] * comb(r + s, r)
               * inv(n, r + s) for r in range(p + 1) for s in range(q + 1))


def rational_cumulants(order):
    # exp(-t) B(t) on the left, with ordinary Taylor coefficients.
    b = [Q(1), Q(0)]
    for n in range(2, order + 1):
        rhs = sum(b[i] * b[j] * kernel(i, j, p, n - i - j - p)
                  for i in range(n) for j in range(min(n, n - i + 1))
                  for p in range(n - i - j + 1))
        lhs = sum(b[i] * Q((-1)**(n - i), factorial(n - i)) for i in range(n))
        b.append((rhs - lhs) * Q(n + 1, n - 1))
    # B' = (log B)' B.
    logb = [Q(0)]
    for n in range(1, order + 1):
        logb.append(b[n] - sum((k * logb[k] * b[n - k] for k in range(1, n)), Q(0)) / n)
    return [factorial(n) * c for n, c in enumerate(logb)]


if __name__ == "__main__":
    c = rational_cumulants(N)
    assert c[2:4] == [7, -19]
    m = 100
    partial = sum(Q(1, j**N) for j in range(1, m + 1))
    scale = 2**N * factorial(N - 1)
    hi = c[N] - scale * partial
    lo = hi - scale * Q(1, (N - 1) * m**(N - 1))
    print(f"rational part = {c[N]}")
    print(f"strict bounds (rounded for display) = {float(lo):.12f}, {float(hi):.12f}")
    assert Q(-860, 1000) < lo < hi < Q(-859, 1000)
    print("Certified: -0.860 < kappa_12 < -0.859.")
