"""Independent floating-point regression for the symbol covariance and variance.

Uses the log toll and direct quadrature only, without the series coefficients,
the rearranged dyadic weights, or any imports from symbol_variance.py.
"""
from functools import lru_cache
from math import fsum, log, log1p, pi


def mesh(step):
    """Tanh-sinh quadrature on (0,1), returning both x and 1-x accurately."""
    # x = 1/(1+exp(-pi*sinh(t))). Form both tails without subtraction.
    from math import cosh, exp, sinh
    for i in range(-int(3.1/step), int(3.1/step)+1):
        t = i*step
        a = exp(-pi*abs(sinh(t)))
        x, y = a/(1+a), 1/(1+a)
        if i > 0:
            x, y = y, x
        yield x, y, step*pi*cosh(t)*x*y


def toll(x, y):
    return 1+2*(x*log(x)+y*log(y))


def test(step):
    nodes = list(mesh(step))
    weighted = [(x, y, w*toll(x, y)) for x, y, w in nodes]
    c0 = 3.5-pi*pi/3

    def slope(u, omu):
        # -h'(v), u = 1/(1+v). Subtract the constant and linear moments
        # of g, and avoid subtracting near-equal quantities near the corner.
        return -2*fsum(w*((log1p(-u*y) if u*y < 0.5 else log(omu+u*x))+u*y)
                       for x, y, w in weighted)

    @lru_cache(None)
    def delta(s):
        # Integrate the kernel directly under u = t/(1+s), t in (0,1).
        z = 1/(1+s)
        def term(t, r, w):
            u, omu = z*t, z*(s+r)
            ratio = s*t/(s+r)
            return w*z*slope(u, omu)*(1/u+(1-ratio**2)/2)
        return fsum(term(*node) for node in nodes)

    cinf = c0-delta(0)
    assert abs(cinf-(pi*pi/6-1.5)) < 1e-11

    def c(s):
        return cinf+delta(s)

    # Test the entire first-pivot integral before splitting the root toll.
    # The two matching child pairs use x and 1-x, respectively.
    def residual(s, t):
        length = 1+s+t
        def term(x, y, w):
            value = length*toll((s+x)/length, (t+y)/length)*toll(x, y)
            value += s*(c(s*x)+c(t))+t*(c(s)+c(t*x))
            value += x*x*(c(s/x)+c0)+y*y*(c0+c(t/y))
            return w*value
        return (c(s)+c(t))-fsum(term(*node) for node in nodes)/length

    err = max(abs(residual(s, t)) for s, t in
              [(0, 0), (0, 1), (0.2, 2.3), (2, 2), (7, 0.01), (47, 13)])
    # Sum by ancestors and descendants. Replace only the distant corrections
    # (j >= 512) by zero. Do not use the series or ceiling-log weights.
    correction = [delta(j) for j in range(512)]
    offdiag = fsum((2**d*cinf+fsum(correction[:2**d]))/4**d
                   for d in range(1, 61))
    variance = 4*c0+8*offdiag
    assert err < 1e-10
    assert 2.191382478966 < variance < 2.191382485028
    print(f'step={step:.3f}  c(infinity)={cinf:.10f}  variance={variance:.9f}'
          '  six recursion residuals below 1e-10')


if __name__ == '__main__':
    for h in (0.125, 0.1):
        test(h)
