"""Exact obstruction to every nontrivial iid convolution root of the Quicksort law.

All intervals are outward enclosures. No floating-point operations are used.
See audit/limit-law.md for the two coefficient identities and error bounds.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial

# Coefficients in ascending order, found by a numerical moment-matrix search.
# The verifier needs only the displayed integers, not the search.
WITNESS = {
    2: [-318200005857, 2408681328537, 13975887282611, -34950593400943,
        -70328418831598, 161847987339725, 44575481020662, -262571256726400,
        152482717335209, 67175230152499, -131877053977635, 81067833627141,
        -28986730145463, 6788709736588, -1081918511423, 117825492459,
        -8570490496, 391901883, -9718208, 73104, 1000],
    3: [-419346, 1476209, 20641372, -28402847, -117214656, 202988921,
        56155505, -338874766, 320386233, -153694815, 43446384, -7487911,
        769389, -43032, 1000],
    5: [5, -788, -1327, 14150, -1014, -54586, 76994, -45232, 13163, -1855, 100],
    7: [2, 55, -58, -880, 1461, 38, -1124, 671, -144, 10],
    8: [0, 1, -17, -25, 180, -224, 107, -20, 1],
}
ORDER = 40
SCALE = 1 << 288
TERMS = 420


def parts(order):
    """Rational cumulant parts via the diagonal identity in the audit."""
    row = [1]
    b = [Q(1), Q(0)]
    a = [Q(1), Q(2)]
    for n in range(1, order + 1):
        row = [n*x + 2*y for x, y in zip(row + [0], [0] + row)]
        if n == 1:
            continue
        # P_n B with the unknown b_n set to zero.
        top = [sum(b[j]*row[i-j] for j in range(min(n, i+1))) for i in range(n+1)]
        lhs = sum(Q((-1)**(n-i), factorial(n-i))
                  * ((n+1)*top[i] + (2*top[i-1] if i else 0)) for i in range(n+1))
        rhs = 2*top[n] + sum(a[h]*a[n-h] for h in range(1, n))
        b.append((rhs-lhs) / ((n-1)*factorial(n)))
        a.append(top[n] + factorial(n)*b[n])
    # c[i] is the coefficient of t^i in t B'/B.
    c = [Q(0)]
    for i in range(1, order+1):
        c.append(i*b[i] - sum(c[h]*b[i-h] for h in range(1, i)))
    return [Q(0)] + [factorial(i-1)*c[i] for i in range(1, order+1)]


@lru_cache(None)
def binomial_tails(terms):
    tail = 0
    result = []
    for j in range(terms, 0, -1):
        tail += comb(terms, j)
        result.append((j, (-1)**(j-1) * tail))
    return tuple(result)


def cumulant_interval(k, rational, scale=SCALE, terms=TERMS):
    """Enclose scale times kappa_k, k >= 2, by integers."""
    total = sum(weight // j**k for j, weight in binomial_tails(terms))
    factor = Q((-2)**k * factorial(k-1), 2**terms) / (1 - Q(1, 2**(k-1)))
    ends = [scale * (rational - v * factor) for v in (total, total + terms + 1)]
    return min(ends) // 1, -((-max(ends)) // 1)


def product(x, y):
    ends = [a*b for a in x for b in y]
    return min(ends), max(ends)


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def multiply(a, x):
    return (a*x[0], a*x[1]) if a >= 0 else (a*x[1], a*x[0])


def moments(kappa):
    # Cell (n,l) encloses SCALE^l times the coefficient of m^{-l}.
    rows = [[(0, 0)] * (ORDER//2+1) for _ in range(ORDER+1)]
    rows[0][0] = (1, 1)
    for n in range(2, ORDER+1):
        for j in range(2, n+1):
            w = multiply(comb(n-1, j-1), kappa[j])
            for l in range(1, (n-j)//2+2):
                rows[n][l] = add(rows[n][l], product(w, rows[n-j][l-1]))
    return rows


def certificate(p, m, rows):
    # Coefficients of SCALE^d (m+z)^d E[P(Y_{m+z})^2] in ascending powers of z.
    d = len(p)-1
    out = [(0, 0)] * (d+1)
    for l in range(d+1):
        value = (0, 0)
        for i, x in enumerate(p):
            for j, y in enumerate(p):
                value = add(value, multiply(x*y, rows[i+j][l]))
        for i in range(d-l+1):
            factor = SCALE**(d-l) * comb(d-l, i) * m**(d-l-i)
            out[i] = add(out[i], multiply(factor, value))
    return out


def main():
    c = parts(ORDER)
    assert c[2:4] == [7, -19]
    assert c[12] == Q(76372354431694636659849988531, 466996528845000000)
    k = [(0, 0)]*2 + [cumulant_interval(j, c[j]) for j in range(2, ORDER+1)]
    assert -860*SCALE < 1000*k[12][0] <= 1000*k[12][1] < -859*SCALE
    print("Second recursion confirms the rational part and sign of cumulant 12.")
    rows = moments(k)
    for m, p in WITNESS.items():
        d = len(p)-1
        coeffs = certificate(p, m, rows)
        bound = -((-coeffs[0][1]) // (SCALE*m)**d)
        assert coeffs[0][1] < 0
        if m == 8:
            assert coeffs[-1] == (0, 0)
            assert all(hi < 0 for lo, hi in coeffs[:-1])
            print("m >= 8: upper bounds on coefficients after multiplying by m^8, in powers of m-8")
            print([ -((-hi) // SCALE**d) for lo, hi in coeffs[:-1] ])
        else:
            print(f"m = {m}: degree {d} square test, expectation <= {bound}")
    print("No iid convolution root of any integer order >= 2. Orders 4 and 6 follow by grouping.")


if __name__ == "__main__":
    main()
