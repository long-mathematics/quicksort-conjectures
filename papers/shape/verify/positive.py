"""Signs of tilted inversions for positive tilts."""

from central import A, C, P, D, interpolate, taumax
from math import comb, factorial
from multiprocessing import Pool


def tails(t, Y):
    w = A(Y) / A(42).sqrt()
    J = [None, A.pi() / 2 - w.atan()]
    for k in range(2, 6):
        J.append(((2 * k - 3) * J[-1] - w / (1 + w * w) ** (k - 1)) / (2 * k - 2))
    # y=√42 w.  1+y²/t²=1-B+B(1+w²)
    B = A(42) / (A(t) ** 2)
    R = {}
    for k in range(0, 9, 2):
        j = k // 2
        R[k] = (
            D[int(128 * t)]
            * A(42).sqrt()
            * sum(
                comb(j, n) * B**n * (1 - B) ** (j - n) * J[5 - n] for n in range(j + 1)
            )
        )
    for k in range(1, 8, 2):
        R[k] = (R[k - 1] * R[k + 1]).sqrt()
    return R


class Row:
    def __init__(self, j):
        self.j = j
        t, h, r, m, T, e, E, x = interpolate(j)
        self.m = m
        self.x = x
        self.h = h
        self.t = t
        Y = taumax(t, h)
        assert (len(T) - 0.5) * h >= Y
        self.R = tails(t, Y)
        self.cells = []
        for i, p in enumerate(T):
            if (i - 0.5) * h >= Y:
                break
            l = 0 if i == 0 else -0.5
            u = min(0.5, Y / h - i)
            z = P([C(1, A(i * h) / t), A(h) / t])
            powers = [p]
            for k in range(1, 9):
                powers.append(powers[-1] * z)
            self.cells.append(
                (i, l, u, powers, ((1 + (A(i + u) * h / t) ** 2).sqrt()), e)
            )

    def one(self, lo, hi, ks):
        h = self.h
        t = self.t
        m = self.m
        x = lo.union(hi)
        X = x - m
        Q = 15
        assert abs(X) * h < 1
        rem = (abs(X) * h / 2) ** (Q + 1) / factorial(Q + 1)
        a = C(-X * h)
        coeff = [C(1)]
        for k in range(1, Q + 1):
            coeff.append(a * coeff[-1] / k)
        poly = P(coeff)
        totals = {k: A(0) for k in ks}
        for i, l, u, powers, R, e in self.cells:
            ph = C(0, -X * (h * i)).exp()
            for k in ks:
                q = (powers[k] * poly).integral()
                value = (q(C(0, u)) - q(C(0, l))) * C(0, -h)
                totals[k] += (ph * value).real - h * (u - l) * R**k * (e + 2 * rem)
        return {k: totals[k] - self.R[k] for k in ks}

    def run(self, ks, lo=None, hi=None, depth=4):
        if lo is None:
            lo = self.x.lower()
            hi = self.x.upper()
        result = self.one(lo, hi, ks)
        bad = [k for k in ks if not result[k] > A("0.0001")]
        if bad and depth:
            mid = (lo + hi) / 2
            left = self.run(bad, lo, mid, depth - 1)
            right = self.run(bad, mid, hi, depth - 1)
            for k in bad:
                result[k] = left[k].min(right[k])
        return result


def check(j):
    row = Row(j)
    if j == 106:
        # A supplementary interval extending the first seven orders down to 8.
        vs = row.run(range(1, 8), A(8), A(9), depth=10)
    elif j == 111:
        # Start the entire eight-order range at 9.
        assert A(9) < row.x.lower()
        vs = row.run(range(1, 9), A(9), row.x.upper(), depth=10)
    else:
        vs = row.run(range(1, 9))
    for k, v in vs.items():
        assert v > A("0.0001"), (j, k, v)
    return min(float(v.lower()) for v in vs.values())


def gaussian(c, k):
    v = (A.pi() / (2 * c)).sqrt()
    for j in range(1, k + 1, 2):
        v *= j / c
    return v


def far():
    # Positive remote tilt in section 4, unweighted main term.
    c = A("1.01")
    assert gaussian(c, 0) - (-18 * c).exp() / (6 * c) > A("1.24")
    assert c * c * gaussian(A(".76"), 6) / (72 * 204) < A(".005")
    assert A(".13") / A(".16") * (gaussian(A(".60"), 0) - gaussian(A(".76"), 0)) < A(
        ".15"
    )
    assert 2 * (-A("10.8")).exp() < A(".00005")
    assert 1 / A(".60") + 18 * (-A("10.8")).exp() < A("1.668")
    assert 8 * (1 + (A(1.875) / A(6.5)) ** 2) ** A(3.5) * A("1.668") / (
        A(6.5) * A(204).sqrt()
    ) < A(".20")
    m0 = 2 * A(6.5).exp() / A(6.5)
    assert m0.sqrt() * A("1.1e-7") * A.pi() * A(42).sqrt() / 2 < A(".000017")


if __name__ == "__main__":
    far()
    with Pool(12) as pool:
        results = list(pool.imap(check, [106] + list(range(111, 216))))
    print(
        "Positive derivative certificates passed. Smallest displayed margin",
        min(results),
    )
