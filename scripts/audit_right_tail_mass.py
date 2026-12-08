"""Independent high-precision spot check of the unexpanded right-tail kernel.

The partner here is an artificial centered +/- 1 variable. This tests the
first-order coefficient, which depends only on the mean. It is neither a
simulation of Quicksort nor rigorous numerical integration. Standard library.
"""
from decimal import Decimal as D, localcontext


def ratio_parts(w, x, u, y, beta):
    """Return (base mass multiplier, 1/w increment, derivative multiplier).

    Solve for the shifted saddle by Newton's method. Compute the J increment
    by integrating its local power series, independently of the 1/x expansion.
    """
    one = D(1)
    g = 1 + 2*u*u.ln() + 2*(1-u)*(1-u).ln()
    z = (x-g-u*y)/(1-u)
    log_ratio = (z/x).ln()
    delta = log_ratio/(1-1/w)
    for _ in range(3):
        delta -= (delta-(1+delta/w).ln()-log_ratio)/(1-1/(w+delta))
    if abs(delta) > D('1e-7'):
        raise ArithmeticError("increase the number of J-series terms")
    # exp(t)/(1+t/w) has coefficient c_j = 1/j! - c_{j-1}/w.
    c = inverse_fact = one
    integral = power = delta
    for j in range(1, 13):
        inverse_fact /= j
        c = inverse_fact - c/w
        power *= delta
        integral += c*power/(j+1)
    shift = (x-z)*w - z*delta + x*integral
    shift -= (2*w+delta+beta)*delta + (1+delta/w).ln()/2
    return ((shift-w).exp()/(1-u), 1/(w+delta)-1/w, (1+delta/w)/(1-u))


def check(saddle, mesh):
    w = D(saddle)
    x = 2*w.exp()/w
    gamma = D('0.5772156649015328606065120900824024310421593359399235988')
    beta = 2*D(2).ln() + 2*gamma - D('0.5')
    mass = {(lam, k): D(0) for lam in (-1, 0, 1) for k in (0, 1, 4)}
    # Trapezoidal quadrature after changing r to exp(t). Both omitted ends
    # are numerically negligible for the saddle points used in this test.
    for j in range(-90*mesh, 7*mesh):
        r = (D(j)/mesh).exp()
        if r > 8*w:
            break
        for y in (-1, 1):
            base, inc, mult = ratio_parts(w, x, r/(x*w), y, beta)
            for lam in (-1, 0, 1):
                term = base*(lam*inc).exp()*r/(2*mesh)
                for k in (0, 1, 4):
                    mass[lam, k] += term*mult**k
    error = max(abs(x*w*w*(value-1) - (lam - 1/(2*(1-1/w))))
                for (lam, k), value in mass.items())
    print(f'w={saddle}, log-mesh=1/{mesh}, largest scaled discrepancy={error:.4E}')
    if error > D('0.0001'):
        raise ArithmeticError("unexpected discrepancy in the raw kernel")


if __name__ == '__main__':
    with localcontext() as ctx:
        ctx.prec = 64
        for saddle in (26, 36, 46):
            for mesh in (8, 10):
                check(saddle, mesh)
