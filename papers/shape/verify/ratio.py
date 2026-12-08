from bounds import *


# for X>=128, R decreases pointwise in X except near endpoint; use upper majorant (1-u)^-10/(1+128u²)^5
# evaluate midpoint upper sum for u in [0,.5]
def test(x, z, r, N=512):
    S = A(0)
    for j in range(N):
        a = A(j) / (2 * N)
        b = 1 - A(j + 1) / (2 * N)
        m = a * a / (a + r * (1 - a))
        n = b * b / (b + r * (1 - b))
        if z is None:
            term = 1 / (n * (1 + x * m))
        else:
            # 1/R^(1/5) = (1+mX)(1+nX)/(1+X)
            # lower via endpoint minimum of (1+(m+n)X)/(1+X)
            term = 1 / (
                ((1 + (m + n) * x) / (1 + x)).min((1 + (m + n) * z) / (1 + z))
                + m * n * x * x / (1 + x)
            )
        S += term**5
    return S / N


def split(x, z, limit, neg=False, n=0):
    r = A(1).min(42 * z / 576) if neg else A(1)
    if test(x, z, r) < limit:
        return 1
    if n >= 14:
        for N in [2048, 8192]:
            if test(x, z, r, N) < limit:
                return 1
        raise ValueError(x, z, r, limit, test(x, z, r, 8192))
    y = (x + z) / 2
    return split(x, y, limit, neg, n + 1) + split(y, z, limit, neg, n + 1)


if __name__ == "__main__":
    assert test(A(128), None, A(1)) < A(".87")
    a = A(128)
    for y in [22.75, 21.25, 19.5, 17.5, 15.25, 13.75, 12.5, 11, 0]:
        b = A(y) ** 2 / 42
        print(y, split(b, a, H(y)), flush=True)
        a = b
    print("neg", split(A(".45"), A(576) / 42, A(1), True))
