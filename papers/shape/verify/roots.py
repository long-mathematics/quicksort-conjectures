from panels import *
from flint import arb_poly as AP

ctx.prec = 220


def panel(n):
    v = []
    with open("pan/%03d" % n) as fp:
        for l in fp:
            a, b, c, d = map(int, l.split())
            v.append(C(A((a, b)), A((c, d))))
    assert len(v) == N
    return P(v)


def prepare():
    global nodes
    nodes = []
    G = [A.legendre_p_root(64, j, weight=True) for j in range(64)]
    M0 = P(coeff("m3600", 150))
    mx = A(1)
    for n in range(Y):
        if n:
            p = panel(n)
            shifted = p(P([0.5, 0.5]))
            bound = sum(abs(z) for z in shifted) + A("1e-41")
            mx = mx.max(bound * (A(".8") * (n + 1)).exp())
        for r, w in G:
            z = (r + 1) / 2
            y = n + z
            g = p(z) * (-2 * I * y * y.log()).exp() if n else M0(I * y)
            nodes.append((y, w * g / 2))
    assert mx < 80
    a = A(".8")
    L = A(120)
    bootstrap = 2 / L * (1 + 42 / L**2) ** 4 * A.pi() * A(42).sqrt() / 2
    assert bootstrap < A(".18")
    tail = 80**2 * L**9 * (-a * L).exp() / (a - 8 / L) / (1 - bootstrap)
    assert tail < A("1e-18")
    analytic = 4 * L * A(20).exp() * 122**9 / 4**128
    nodal = 2 * L**10 * A("1e-41")
    trunc = 2 * L**10 * A("7.5") ** 73 / f[73]
    assert analytic + nodal + trunc + tail < A("1e-16")
    print("Checked common quadrature error and Fourier tail.", flush=True)


def row(j):
    # x in [j/8,(j+1)/8]
    x0 = A(2 * j + 1) / 16
    K = 72
    mu = [C(0)] * (K + 10)
    for y, w in nodes:
        c = w * (-I * y * x0).exp()
        for k in range(len(mu)):
            mu[k] += c
            c *= y
    u = [(v * (-I) ** k).real for k, v in enumerate(mu)]
    polys = {k: AP([u[k + i] / f[i] for i in range(K + 1)]) for k in range(0, 10)}

    def test(k, z):
        return polys[k](z - x0) + A(0, A("1e-16") / A(120) ** (9 - k))

    def sign(q):
        return 1 if q > 0 else -1 if q < 0 else 0

    if j == -3:
        l = A("-.27163555740051390186430735086")
        r = A("-.27163555740051390186430735085")
        assert test(1, l) > 0 and test(1, r) < 0
        H = test(0, (l + r) / 2) / A.pi() + A(0, 17 * (r - l) ** 2 / (8 * A.pi()))
        assert (
            A(".67923686313032849360165976733")
            < H
            < A(".67923686313032849360165976734")
        )
        print("Peak height", H, flush=True)

    def go(k, a, b, depth=0):
        v = test(k, a.union(b))
        if sign(v):
            return []
        left, right = sign(test(k, a)), sign(test(k, b))
        if left * right and sign(test(k + 1, a.union(b))):
            if left == right:
                return []
            return [(k, float(a), float(b))]
        if depth >= 25:
            raise ArithmeticError((j, k, float(a), float(b), str(v)[:80]))
        c = (a + b) / 2
        return go(k, a, c, depth + 1) + go(k, c, b, depth + 1)

    return sum((go(k, A(j) / 8, A(j + 1) / 8) for k in range(1, 9)), [])


if __name__ == "__main__":
    prepare()
    import multiprocessing as mp

    with mp.get_context("fork").Pool(20) as pool:
        rs = sum(pool.map(row, range(-20, 72)), [])
        for j in range(1, 9):
            intervals = [(a, b) for k, a, b in rs if k == j]
            assert len(intervals) == (j if j < 8 else 10)
            print(j, intervals)
        print("All zeros counted. Each is simple.")
