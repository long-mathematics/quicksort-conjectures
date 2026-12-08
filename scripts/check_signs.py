"""Obstruction to just eleven sign changes of the eleventh density derivative.

See notes/sign-changes.md. All intervals have integer endpoints at scale S.
No numerical root locations or floating-point operations enter the test.
"""
from math import comb
from check_cumulant import rational_cumulants
from check_roots import parts, cumulant_interval, product, add, multiply

N = 11
S = 1 << 480
TERMS = 1152
# Ascending coefficients of an integer test polynomial found by searching
# the moment matrix. Only the resulting witness is needed for verification.
P = [
    -534826, 16926860, 863099254,
    -5411513573, -211200689008, 1165552850876,
    20168958535077, -146891069491679, -777104943258544,
    9463500400626483, -2099776490546461, -288033093494276915,
    1076176376337602362, 2374101930333398609, -28534054689598288197,
    68392932195242437903, 130456697692622221274, -1292023329076557789842,
    3573039332077464517820, -2181721894024502937211, -19243247075039520793094,
    88515366664831409203395, -226696510320273534986324, 416785018538991610617514,
    -589543920378433720586465, 655219583170401982800722, -566877743669683128741645,
    359948495672198939168553, -128550322618603323016688, -39663069403243493614103,
    112021287087974324942727, -109980254056359779360478, 75508867762584336669348,
    -40553082322388144596810, 17685106493675581039507, -6351318644489392133901,
    1884667509275415091316, -460464086412521190385, 91767942962342950736,
    -14685194181955820181, 1841614265865148253, -174292968759566323,
    11701091810172783, -496410866569442, 10000000000000,
]


def divide(interval, n):
    lo, hi = interval
    assert n > 0
    return lo // n, -((-hi) // n)


def main():
    order = 2*len(P)
    rational = parts(order)
    assert rational[:13] == rational_cumulants(12)
    kappa = [(0, 0)]*2 + [cumulant_interval(j, rational[j], S, TERMS)
                           for j in range(2, order+1)]
    moments = [(S, S)]
    a = [(S, S)]
    c = [(0, 0)]
    for j in range(1, order+1):
        total = (0, 0)
        for i in range(2, j+1):
            total = add(total, multiply(comb(j-1, i-1), product(kappa[i], moments[j-i])))
        moments.append(divide(total, S))
        a.append(divide(multiply(comb(N+j, j), moments[j]), N**j))
        # c is the ordinary series for z A'(z) / A(z).
        value = multiply(j*S, a[j])
        for i in range(1, j):
            value = add(value, multiply(-1, product(c[i], a[j-i])))
        c.append(divide(value, S))
    logs = [(0, 0)] + [divide(c[j], j) for j in range(1, order+1)]
    square = (0, 0)
    for i, x in enumerate(P):
        for j, y in enumerate(P):
            square = add(square, multiply(x*y, logs[i+j+2]))
    lo, hi = square
    assert lo <= hi < -67000000*S
    print(f"Derivative {N}, moments through order {order}, polynomial degree {len(P)-1}.")
    print(f"Integer bounds on square test: [{lo//S}, {-((-hi)//S)}].")
    print("The eleventh derivative has at least thirteen sign changes.")


if __name__ == "__main__":
    main()
