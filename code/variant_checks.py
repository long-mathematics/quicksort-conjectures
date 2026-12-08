"""Exact regressions for notes/variants.md and notes/deviations.md.

The urn tracks all boundary counts, including zero-key slots. Its first
and second raw moment sums are scaled by n!, so each update is integral.
Only the last component is needed for comparison with the root recurrence.
"""
from fractions import Fraction as Q
from math import comb, factorial, prod


def urn(k, limit):
    v = [1] + [0] * (k - 1)
    m = [[0] * k for _ in range(k)]
    m[0][0] = 1
    for n in range(limit + 1):
        assert sum((i + 1) * v[i] for i in range(k)) == (n + 1) * factorial(n)
        yield Q(v[-1], factorial(n)), Q(m[-1][-1], factorial(n))
        # A leaf with j keys has j+1 insertion gaps. A full leaf splits.
        V = [(n + 1) * x for x in v]
        M = [[(n + 1) * x for x in row] for row in m]
        for j in range(k):
            delta = ((j, -1), (j + 1, 1) if j + 1 < k else (0, k + 1))
            for i, a in delta:
                V[i] += (j + 1) * a * v[j]
                for l in range(k):
                    z = (j + 1) * a * m[j][l]
                    M[i][l] += z
                    M[l][i] += z
                for l, b in delta:
                    M[i][l] += (j + 1) * a * b * v[j]
        v, m = V, M


def root_split(k, limit):
    # One marked gap and two distinct marked gaps in a uniform composition.
    u, w = [], []
    for n in range(limit + 1):
        if n < k:
            a = b = Q(n == k - 1)
        else:
            size = n - k
            den = comb(n, k)
            a = (k + 1) * sum(comb(n - i - 1, k - 1) * u[i]
                              for i in range(k - 1, size + 1)) / Q(den)
            b = (k + 1) * sum(comb(n - i - 1, k - 1) * w[i]
                              for i in range(k - 1, size + 1)) / Q(den)
            b += k * (k + 1) * sum(
                comb(n - i - j - 2, k - 2) * u[i] * u[j]
                for i in range(k - 1, size - k + 2)
                for j in range(k - 1, size - i + 1)
            ) / Q(den)
        u.append(a)
        w.append(b)
        yield a, b


def insertion(n, start, binary):
    # Given a sorted prefix of size j, count comparisons at every new rank.
    ans = Q(0)
    for j in range(start, n):
        cost = 0
        for r in range(j + 1):
            if binary:
                lo, hi = 0, j
                while lo < hi:
                    mid = (lo + hi) // 2
                    cost += 1
                    if r <= mid:
                        hi = mid
                    else:
                        lo = mid + 1
            else:
                cost += min(j, j - r + 1)
        ans += Q(cost, j + 1)
    return ans


def check_weights(m, order):
    # Interpolate the discrete average polynomial at grid lengths j*m.
    # For right endpoints the target is the average polynomial at length -1.
    c = [(-1)**(j - 1) * comb(order, j) *
         prod(1 + Q(1, m*l) for l in range(1, order + 1) if l != j)
         for j in range(1, order + 1)]
    if order >= 2:
        # Length zero would report 1/2 instead of 0 on the linear monomial.
        assert sum((-1)**(j-1) * comb(order, j) * Q(j*m + 1, 2)
                   for j in range(1, order + 1)) == Q(1, 2)
    for degree in range(order):
        acc = sum(a * Q(sum(i**degree for i in range(1, j*m + 1)), j*m)
                  for j, a in enumerate(c, 1))
        assert acc == (1 if degree == 0 else 0)
    # The next power must fail, detecting a test that ignores the degree.
    assert sum(a * Q(sum(i**order for i in range(1, j*m + 1)), j*m)
               for j, a in enumerate(c, 1)) != 0


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for k, limit in ((2, 28), (3, 36), (7, 54), (64, 204)):
        left, right = list(urn(k, limit)), list(root_split(k, limit))
        assert left == right
        assert any(w > u for u, w in left)  # two or more leaves with positive probability
        print(f"K={k}, n=0..{limit}: urn and split moments agree")
    routines = [Q(comb(63, 2)), insertion(63, 1, False),
                insertion(63, 1, True), Q(comb(32, 2)) + insertion(63, 32, False)]
    assert len(set(routines)) == 4
    assert 976 <= routines[1] <= 1039 and routines[2] <= 372
    assert 1224 <= routines[3] <= 1256
    print("Size-63 exact means in note order:", *(str(q) for q in routines))
    for m in (1, 2, 7, 31):
        for order in range(1, 15):
            check_weights(m, order)
    print("Discrete extrapolation passed 56 cases including the next-degree negative controls.")
