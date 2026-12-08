from flint import arb as A, acb as C, acb_poly as P, ctx
from math import ceil

ctx.prec = 100


# FLINT arb_dump_file stores the two signed dyadics in hexadecimal.
def unpack(a, b, c, d):
    return A((a, b), (c, d)) if c >= 0 else A.nan()


MESH = [
    (a + (i + 0.5) * h, h)
    for a, b, h in [
        (-64, -32, 2),
        (-32, -16, 1),
        (-16, -4, 0.5),
        (-4, 1, 0.25),
        (1, 2.5, 0.125),
        (2.5, 4.5, 0.0625),
        (4.5, 5.5, 0.03125),
        (5.5, 6.5, 0.015625),
    ]
    for i in range(int((b - a) / h))
]
assert len(MESH) == 216


def read(j):
    f = open("qgrid/%04d" % j)
    t, h = map(float, f.readline().split())
    assert (t, h) == MESH[j]
    v = []
    for l in f:
        a = [int(z, 16) for z in l.split()]
        if any(a[k] == 0 and a[k + 1] != 0 for k in (0, 2, 4, 6)):
            assert len(v) >= 11
            break
        v.append(C(unpack(*a[:4]), unpack(*a[4:])))
    assert len(v) >= 11 and v[2].real > 0
    return t, h, v[0].real, v[1].real, v[2:]


def jets(j):
    t, h, L, R, v = read(j)
    r = v[0].real
    # Any finite dyadic center works. Only here do we use a preliminary mean from the first value
    mu = float((v[1] / r).arg()) * 8 / h
    # avoid phase wrapping via real logarithmic differences
    k = round(
        (float((R.log() - L.log()) / (10 * h)) - mu) * h / (8 * 6.283185307179586)
    )
    mu += k * (8 * 6.283185307179586) / h
    a = (L * (5 * A(mu) * h).exp() + R * (-5 * A(mu) * h).exp()) / r
    u = [z / r * C(0, -A(mu) * (i * h / 8)).exp() for i, z in enumerate(v)]
    w = [C(0, i / 8) for i in range(-8, 9)]
    T = []
    for i in range(0, len(v) - 8, 8):
        p = P.interpolate(
            w,
            [u[k] if k >= 0 else u[-k].conjugate() for k in range(i - 8, i + 9)],
            algorithm="barycentric",
        )
        T.append(p)
    return t, h, r, mu, a, T
