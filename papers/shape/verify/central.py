from bounds import *
from multiprocessing import Pool

D = [A(tuple(map(int, l.split()))) for l in open("qd")]


assert len(D) == 832 and all(0 < v <= 1 for v in D)


def interpolate(j):
    t, h, r, m, a, T = jets(j)
    assert a < 10
    e = err(a, 0.711)
    B = box(e)
    E = err(a, 0.9)

    # t-dependent range for x
    def mean(d):
        return A(m) + (T[0].derivative()(d).real + box(E / 0.39)) / (
            h * (T[0](d).real + B)
        )

    return (t, h, r, m, T, e, E, mean(-0.5).union(mean(0.5)))


def taumax(t, h):
    if t >= 0:
        return Y(t + h * 0.5)
    return 24 if t > -4 else 32 if t > -16 else 44 if t > -32 else 54


def tail(t, h, Y0):
    # integral y² envelope exact trig recurrence
    c = 42 if t >= 0 else 42 - 19 * t
    d = D[int(t * 128)] if t >= 0 else A(1)
    w = A(Y0) / A(c).sqrt()
    J = A.pi() / 2 - w.atan()
    for k in range(2, 6):
        B = J
        J = ((2 * k - 3) * B - w / (1 + w * w) ** (k - 1)) / (2 * k - 2)
    return d * A(c) ** 1.5 * (B - J)


def trial(j, part=0, n=1):
    t, h, r, m, T, e, E, x = interpolate(j)
    y = taumax(t, h)
    assert (len(T) - 0.5) * h >= y
    b = tail(t, h, y)
    # integrate each polynomial by expanding the phase at its midpoint
    X = x.mid() - m + x.rad() * A((2 * part + 1 - n) / n, 1 / n)
    assert abs(X) * h < 1
    total = A(0)
    for i, p in enumerate(T):
        if (i - 0.5) * h >= y:
            break
        l = 0 if i == 0 else -0.5
        u = min(0.5, y / h - i)
        if u <= l:
            continue
        # pure phase across the cell
        a = C(-X * h)
        ph = C(0, -X * (h * i)).exp()
        coeff = [C(1)]
        for k in range(1, 10):
            coeff.append(a * coeff[-1] / k)
        q = (p * P(coeff) * P([(i * h) ** 2, C(0, -2 * i * h * h), -h * h])).integral()
        value = (q(C(0, u)) - q(C(0, l))) * C(0, -h)
        total += (ph * value).real - h * (u - l) * ((i + u) * h) ** 2 * (
            e + 2 * (abs(X) * h / 2) ** 10 / 3628800
        )
    if not total > b and n == 1:
        children = [trial(j, k, 8) for k in range(8)]
        assert all(z[-1] for z in children)
        return min(children, key=lambda z: z[3])
    return j, t, float(x.mid()), float(total.lower()), float(b.upper()), total > b


if __name__ == "__main__":
    with Pool(16) as p:
        results = list(p.imap(trial, range(216)))
        assert all(z[-1] for z in results)
        print(
            "All 216 inversion tests passed. Smallest displayed margin",
            min(z[3] - z[4] for z in results),
        )
