"""Exact Rouché certificate for the root used in notes/variants.md.

Run with Python 3, no third-party dependencies.  Gaussian integer pairs
represent the real and imaginary parts. All comparisons use integers.
"""

from math import factorial

K = 64
Q = 10**6
A, B = 1772284, 1687235

# Coefficients in increasing order of the Gaussian integer polynomial
# Q**K P((A+iB+z)/Q), P(s) = prod_{j<K}(s+j) - (K+1)!.
poly = [(1, 0)]
for j in range(K):
    new = [(0, 0)] * (len(poly) + 1)
    for i, (u, v) in enumerate(poly):
        a, b = new[i]
        new[i] = a + (A + j*Q)*u - B*v, b + B*u + (A + j*Q)*v
        new[i+1] = u, v
    poly = new
poly[0] = poly[0][0] - factorial(K+1) * Q**K, poly[0][1]

# On |z|=1, the linear monomial dominates everything else.
lower = max(map(abs, poly[1]))
upper = sum(abs(u) + abs(v) for i, (u, v) in enumerate(poly) if i != 1)
if not (lower > upper and 4*(A-1) > 7*Q and B > 1):
    raise ArithmeticError("Root certificate failed")
print("Certified one nonreal root with real part above 7/4.")
print("Linear lower bound / remainder upper bound >", (1000*lower//upper)/1000)
