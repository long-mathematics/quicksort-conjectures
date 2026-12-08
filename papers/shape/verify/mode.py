"""Bracket the mode by inverting once more at t = -1/8."""

from central import interpolate, A, C, P


def score(x):
    t, h, r, m, T, e, E, unused = interpolate(71)
    assert t == -0.125 and (len(T) - 0.5) * h >= 24
    X = x - m
    assert abs(X) * h < 1
    z = A(0)
    for i, p in enumerate(T):
        if (i - 0.5) * h >= 24:
            break
        l = 0 if i == 0 else -0.5
        u = min(0.5, 24 / h - i)
        a = C(-X * h)
        ph = C(0, -X * (h * i)).exp()
        coeff = [C(1)]
        for k in range(1, 10):
            coeff.append(a * coeff[-1] / k)
        q = (p * P(coeff) * P([C(-t, -i * h), -h])).integral()
        v = (q(C(0, u)) - q(C(0, l))) * C(0, -h)
        z += (ph * v).real
        z += A(
            0,
            h
            * (u - l)
            * ((i + u) * h + abs(t))
            * (e + 2 * (abs(X) * h / 2) ** 10 / 3628800),
        )
    c = A(42) - 19 * A(t)
    return z + A(0, (1 + abs(A(t)) / 24) * c / 8 / (1 + 576 / c) ** 4)


lo, hi = score(A("-.2717")), score(A("-.2716"))
print("Scaled derivative lower and upper bounds", lo.lower(), hi.upper())
assert lo > 0 and hi < 0
