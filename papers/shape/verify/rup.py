from flint import arb as A, ctx

ctx.prec = 80


# K(t)<=t² t<=.25. Verify piecewise using convexity
def bounds(nd, sgn, last):
    h = 1 / A(nd)
    a = [(i * h) ** 2 for i in range(nd // 4 + 1)]

    def L(t):
        return 0 if t == 0 else t * t.log()

    def phi(x):
        if abs(x) < A("1e-10"):
            return A("1.000000001")
        return x.expm1() / x

    for i in range(len(a), int(last * nd) + 1):
        t = i * h
        c = [
            (a[j] + a[i - j] + sgn * (t + 2 * (L(j * h) + L((i - j) * h) - L(t))))
            for j in range(1, i)
        ]
        B = (
            sum(
                (
                    (x - a[-1]).exp()
                    * phi(y - x)
                    * ((h / 4 * (1 / A(j) + 1 / A(i - 1 - j))).exp() if sgn < 0 else 1)
                    for j, (x, y) in enumerate(zip(c, c[1:]), 1)
                ),
                A(0),
            )
            / i
        )

        def good(d):
            return (
                B * (-d).exp()
                + 2
                * (sgn * t + (h if sgn < 0 else 0)).exp()
                / i
                * phi(c[0] - a[-1] - sgn * t - d)
            ) < 1

        lo = 0
        hi = 1
        while not good(A(hi)):
            hi *= 2
        for _ in range(26):
            mid = (hi + lo) / 2
            if good(A(mid)):
                hi = mid
            else:
                lo = mid
        assert good(A(hi))
        a.append(a[-1] + hi)
    return a


B = bounds(60, 1, 7.5)
assert B[180] < 6
assert B[60] < A(".41") and B[120] < A("1.7")
for i, c in [(240, 16.5), (288, 38.5), (330, 78), (450, 516)]:
    print(i, B[i])
    assert B[i] < c
N = 60
B = bounds(N, -1, 16)


def f(t):
    return A(".56") * t * t.log() - A(".22") * t


for i in range(N * 16):
    l = A(i) / N
    r = A(i + 1) / N
    lower = f(l) if i >= 60 else -A(".31")
    assert B[i + 1] - lower < (A(".99") if i < 8 * N else A(0)), (l, B[i + 1] - lower)
print("Negative-axis comparison verified.")
