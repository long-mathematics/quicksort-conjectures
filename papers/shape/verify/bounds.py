from common import *
# rational except explicit Arb enclosures


def Y(t):
    for s, y in [
        (0.5, 22.75),
        (1, 21.25),
        (1.5, 19.5),
        (2, 17.5),
        (2.5, 15.25),
        (2.75, 13.75),
        (3, 12.5),
        (3.25, 10.75),
        (3.5, 9),
        (3.75, 7.5),
        (4, 6.5),
        (4.25, 5.25),
        (4.5, 4.375),
        (4.75, 4.125),
        (5, 3.875),
        (5.5, 3.375),
        (5.75, 3),
        (6, 2.625),
        (6.25, 2.25),
        (6.5, 1.875),
    ]:
        if t <= s:
            return y
    return 1.875


def H(y):
    return (
        A(
            next(
                v
                for s, v in [
                    (22.75, 87),
                    (21.25, 101),
                    (19.5, 124),
                    (17.5, 157),
                    (15.25, 204),
                    (13.75, 237),
                    (12.5, 266),
                    (11, 291),
                    (0, 300),
                ]
                if y >= s
            )
        )
        / 100
    )


# analytic interpolation remainder for |w|<=.71; for derivatives use .9
def err(a, r):
    R = A(r)
    e = a * R / (5 - R)
    for i in range(1, 9):
        e *= (R**2 + (i / 8) ** 2) / (25 - (i / 8) ** 2)
    return e.upper()


def box(e):
    return A(0, e)


def jet(j):
    t, h, r, m, a, T = jets(j)
    assert a < 10
    return t, h, r, m, err(a, 0.711), T


def realdata(n):
    K = [None] * (n * 13 // 2 + 1)
    for j in range(72, 216):
        t, h, r, m, e, T = jet(j)
        for i in range(int(n * (t - h / 2)), int(n * (t + h / 2)) + 1):
            d = i / n - t
            K[i] = r.log() + m * A(d) + (T[0](d / h).real + box(e)).log()
    return K


def compute(n):
    K = realdata(n)
    x = [A(i) / n for i in range(len(K))]
    L = [2 * v * v.log() if i else A(0) for i, v in enumerate(x)]
    J = [k + l for k, l in zip(K, L)]
    U = [s.exp() for s in J]
    D = []
    floorD = A(1) / 10**7
    for i in range(len(K) - 1):
        t = i / n
        b = (i + 1) / n
        y = Y(b)
        c = x[i + 1] / (x[i + 1] ** 2 + y * y).sqrt()
        R = H(y) * (-A(".386") * x[i] + K[i // 2] + K[(i + 1) // 2] - K[i]).exp()
        if t < 2:
            assert c + R < 1, (i, c, R)
            D.append(A(1))
            continue
        # v >= j/n. use trapezoids of a convex function
        N = i // 2
        M = 2 * x[i + 1].exp() / x[i + 1] / U[i] / n
        w = [M * U[j] * U[i - j] for j in range(N + 1)]
        p = w[N] * (i + 1 - 2 * N) / 2
        # majorant for values before current block, increasing with v
        d = [D[i - 1]]
        for j in range(1, N + 1):
            d.append(d[-1].max(D[i - 1 - j]))
        z = A(0)
        for j in range(N, 0, -1):
            if j < N:
                p += (w[j] + w[j + 1]) / 2
            z += (d[j] - d[j - 1]) * p.min(A(1))
        # if current value larger than d0, absorb it
        v = (c * (d[0] + z) + R).max(
            (c * z + R) / (1 - c) if not c * (d[0] + z) + R < d[0] else A(0)
        )
        v = (v * A("1.002")).max(floorD)
        if t >= 5:
            v = v.max(A("1e-7") * (2 * (A("6.5") - x[i])).exp())
        assert v < 1
        assert v > c * (d[0].max(v) + z) + R
        D.append(v.upper())
        if (i + 1) % (n // 4) == 0:
            print(b, float(D[-1]), flush=True)
    return D


if __name__ == "__main__":
    n = 128
    D = compute(n)
    for i, v in enumerate(D):
        if i >= 5 * n:
            assert v < A("1.02e-7") * (2 * (A("6.5") - A(i + 1) / n)).exp()
    with open("qd", "w") as f:
        for v in D:
            a, b = v.man_exp()
            print(a, b, file=f)
