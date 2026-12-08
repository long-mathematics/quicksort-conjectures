"""Rational enclosure of the fair-bit limit variance. See notes/symbols.md."""
from fractions import Fraction as Q


def atan_bounds(m, terms=24):
    """Enclose atan(1/m) between two consecutive alternating partial sums."""
    s = sum(Q((-1)**i, (2*i+1)*m**(2*i+1)) for i in range(terms))
    t = s + Q((-1)**terms, (2*terms+1)*m**(2*terms+1))
    return min(s, t), max(s, t)


def enclose(K=2400, N=36, J=512):
    """Keep K terms for c(infinity), N powers for the correction and j <= J."""
    assert K >= N >= 2 and J >= 1
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    pi_lo, pi_hi = 16*a-4*d, 16*b-4*c
    c0_lo, c0_hi = (Q(7, 2)-pi**2/3 for pi in (pi_hi, pi_lo))
    # c(infinity) = c(0)/2 + sum a_k (1/(k+2) + 1/(k+3)).
    H = Q(3, 2)
    partial = Q(0)
    coeff = [Q(0)]*(N+1)
    for k in range(K):
        H += Q(1, k+3)
        ak = 2*(1-2*H/(k+4))/((k+1)*(k+2)*(k+3))
        assert ak > 0
        partial += ak*(Q(1, k+2)+Q(1, k+3))
        if k+2 <= N:
            coeff[k+2] += (k+1)*ak/(k+2)
            for n in range(k+3, N+1):
                coeff[n] += (k+1)*ak*(k+4)/(n*(n+1)*(n+2))
    inf_lo = c0_lo/2 + partial
    inf_hi = c0_hi/2 + partial + Q(4, 3*K**3)
    # Round each rational polynomial contribution down on a fixed grid.
    scale = 10**20
    units = 0
    for j in range(1, J+1):
        v = Q(0)
        for coeff_n in reversed(coeff):
            v = v/(j+1) + coeff_n
        weight = Q(4, 3*4**j.bit_length())
        units += (weight*v*scale)//1
    corr = Q(units, scale)
    err = Q(J, scale) + c0_hi*(Q(1, 2**(N+1))+Q(4, 9*(J+1)**3))
    lo = 4*c0_lo + 8*((c0_lo+2*inf_lo)/3 + corr)
    hi = 4*c0_hi + 8*((c0_hi+2*inf_hi)/3 + corr + err)
    return lo, hi


if __name__ == '__main__':
    lo, hi = enclose()
    digits = 12
    scale = 10**digits
    low, high = (lo*scale)//1, -((-hi*scale)//1)
    for label, value in [('lower', low), ('upper', high)]:
        print(f'{label} = {value//scale}.{value%scale:0{digits}d}')
