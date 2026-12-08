"""Finite transport stress test using exact permutation counts through size 64.

Integer convolution and monotone coupling are exact. Only the displayed
distance ratios use floating point, after taking normalized moments.
"""
from fractions import Fraction as Q
from math import comb, factorial, lcm, log

N = 64
WIDTH = (factorial(N).bit_length() + 7)//8
BITS = 8*WIDTH


def laws():
    # Base 2**BITS exceeds every possible coefficient, since the total
    # multiplicity at size n is n!. Nonnegative terms prevent cancellation.
    polys = [1]
    for n in range(1,N+1):
        lo = sum(comb(n-1,j)*polys[j]*polys[n-1-j] for j in range(n//2))
        mid = comb(n-1,n//2)*polys[n//2]**2 if n % 2 else 0
        polys.append((2*lo + mid) << (BITS*(n-1)))
    return polys


def atoms(poly, n):
    raw = poly.to_bytes(WIDTH*(1+n*(n-1)//2),'little')
    w = [int.from_bytes(raw[i:i+WIDTH],'little') for i in range(0,len(raw),WIDTH)]
    assert sum(w) == factorial(n)
    H = sum(Q(1,j) for j in range(1,n+1))
    H2 = sum(Q(1,j*j) for j in range(1,n+1))
    mu = 2*(n+1)*H - 4*n
    var = 7*n*n - 4*(n+1)**2*H2 - 2*(n+1)*H + 13*n
    assert sum(i*a for i,a in enumerate(w)) == mu*factorial(n)
    assert sum(i*i*a for i,a in enumerate(w)) == (mu*mu+var)*factorial(n)
    if n >= 3:
        assert any(a and b for a,b in zip(w,w[1:]))  # lattice span one
    return [(i,a*factorial(N)//factorial(n)) for i,a in enumerate(w) if a], mu


def ratios(n, law):
    (x,mx),(y,my) = law[n],law[2*n]
    d = lcm(mx.denominator,my.denominator)
    tot = {1:0, 2:0, 4:0}
    x, y = x[::-1], y[::-1]
    matched = 0
    while x and y:
        i,a = x.pop()
        j,c = y.pop()
        w = min(a,c)
        matched += w
        dist = abs(d*(2*(i-mx)-(j-my)))
        assert dist.denominator == 1
        for p in tot:
            tot[p] += w*dist.numerator**p
        if a > w:
            x.append((i,a-w))
        if c > w:
            y.append((j,c-w))
    assert not x and not y and matched == factorial(N)
    scale = log(n)/n - log(2*n)/(2*n)
    return [(tot[p]/(factorial(N)*(2*n*d)**p))**(1/p)/scale for p in tot]


if __name__ == '__main__':
    law = [atoms(poly,n) for n,poly in enumerate(laws())]
    print('Count, mean, variance and applicable span checks passed at sizes 0 through 64.')
    print('n   W_p(Y_n,Y_2n) / (r_n-r_2n) for p=1,2,4 (rounded)')
    for n in (8,16,32):
        print(f'{n:2}  ' + '  '.join(f'{v:.6f}' for v in ratios(n,law)))
