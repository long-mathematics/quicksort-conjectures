"""Independent checks of the second paper's zeta and beta calculations.

Run with python3 check_paper2_cross.py [path/to/check_paper2.py].
The main paper verifier supplies only the candidate rational Taylor data
and intervals checked here. No repository modules or third-party packages
are required. The modular checks are diagnostics, not an equality proof.
"""
from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path
import runpy
import sys


def em_checks(c, intervals, scale):
    """Euler-Maclaurin for zeta(k), starting at N=360 and using 180/181 terms.

    Consecutive truncations bracket the tail for positive k. One proof uses
    the gamma integral for the tail with kernel 1/(1-exp(-t)). In
    1/(1-exp(-t)) = 1/t + 1/2 + sum_{j>=1} 2t/(t^2+(2*pi*j)^2)
    expand each denominator by the finite geometric formula. Its remainder
    has the sign of the first omitted term and is no larger in modulus.
    The kernel coefficients are B_{2a}/(2a)! by the Bernoulli generating
    function. Integrating against t^(k-1) exp(-Nt)/Gamma(k) preserves the
    inequalities and produces the factorial ratios below.
    """
    start, last = 360, 181
    bernoulli = [Q(1)]
    for n in range(1, 2*last+1):
        bernoulli.append(-sum(comb(n+1, i)*bernoulli[i] for i in range(n))/(n+1))
    for k in range(2, len(c)):
        z = sum(Q(1, i**k) for i in range(1, start))
        z += Q(1, (k-1)*start**(k-1))+Q(1, 2*start**k)
        for a in range(1, last+1):
            previous = z
            z += bernoulli[2*a]*Q(factorial(k+2*a-2),
                                   factorial(2*a)*factorial(k-1)*start**(k+2*a-1))
        endpoints = [scale*(c[k]-(-2)**k*factorial(k-1)*v) for v in (previous, z)]
        lo, hi = intervals[k]
        if not (lo < min(endpoints) <= max(endpoints) < hi):
            raise ArithmeticError(f"independent zeta enclosure failed at order {k}")
    print(f"Euler-Maclaurin brackets fit inside all {len(c)-2} intervals, orders 2..{len(c)-1}.")


def direct_beta(b, prime):
    """Integrate the original kernel with no polynomial multiplier.

    Let R_h(v) = L_h(v)B(v), with L_h = product_{i<=h} (i+2v).
    In degree n the desired right-hand side is the sum over h=0..n of
    [v^h w^(n-h)] R_h(v) R_{n-h}(w) / L_{n+1}(v+w).
    The bivariate coefficients of the reciprocal are ordinary coefficients
    times a binomial coefficient. All operations here are over F_prime.
    """
    limit = len(b)-1
    bm = [q.numerator*pow(q.denominator, -1, prime) % prime for q in b]
    poly = [1]
    rev = []
    for n in range(limit+1):
        # rev[h][i] is [v^(h-i)] R_h(v).
        rev.append([sum(poly[n-i-j]*bm[j] for j in range(n-i+1)) % prime
                    for i in range(n+1)])
        poly = [((n+1)*x+2*y) % prime for x, y in zip(poly+[0], [0]+poly)]
        inv = [pow(poly[0], -1, prime)]
        for j in range(1, n+1):
            inv.append(-inv[0]*sum(poly[i]*inv[j-i] for i in range(1, j+1)) % prime)
        kernel = [[inv[i+j]*comb(i+j, j) % prime for j in range(n-i+1)]
                  for i in range(n+1)]
        rhs = sum(a*y*kernel[i][j] for h in range(n+1)
                  for i, a in enumerate(rev[h]) for j, y in enumerate(rev[n-h]))
        lhs = sum(bm[h]*pow(factorial(n-h), -1, prime)*(-1)**(n-h)
                  for h in range(n+1))
        if (lhs-rhs) % prime:
            raise ArithmeticError(f"direct beta recurrence failed at {n} modulo {prime}")
    print(f"Original beta recursion verified modulo {prime}, degrees 0..{limit}.")


if __name__ == "__main__":
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("check_paper2.py")
    data = runpy.run_path(str(path))
    c, b, _ = data["rational_parts"]()
    em_checks(c, data["zeta_intervals"](c), data["S"])
    for p in (1000000007, 1000000009, 998244353):
        direct_beta(b, p)
