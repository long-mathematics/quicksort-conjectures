"""Certify positive log curvature for the dyadic noncentral chi-square limits."""

from math import factorial

from flint import acb as C
from flint import arb as A
from flint import arb_poly as P
from flint import ctx

LEVELS = 12
SERIES = 16
OMEGA = 32
DEGREE = 12


def cumulants(z):
    """Two coefficients of the centered log transform, affine in noncentrality."""
    central = C(0)
    extra = C(0)
    for j in range(LEVELS):
        n = 2**j
        s = 2 * z / n
        central += -z - A(n) / 2 * (1 - s).log()
        extra += 2 * z * z / (n * (1 - s))
    for k in range(2, SERIES + 1):
        term = 2**LEVELS * (2 * z / 2**LEVELS) ** k / (2 * (1 - A(2) ** (1 - k)))
        central += term / k
        extra += term
    radius = 2 * abs(z) / 2**LEVELS
    assert radius < 1
    # Each omitted geometric level sum costs at most two.
    error = 2**LEVELS * radius ** (SERIES + 1) / (1 - radius)
    disk = C(A(0, error.upper()), A(0, error.upper()))
    return central + disk, extra + disk


def setup():
    """Tilted Fourier quadrature, with a common error for each real parameter."""
    t = A(1) / 4
    x = A(23) / 2
    lam = A(47) / 100
    zero = cumulants(C(t))
    c, e = cumulants(C(t + A(1) / 8))
    M = (c.real - zero[0].real + lam * (e.real - zero[1].real).max(A(0))).exp()
    # Analytic frequency disks of radius 1/8, with half-cell 1/32.
    err = [
        2
        * OMEGA
        * (OMEGA + 1) ** j
        * (x / 8).exp()
        * M
        * (A(1) / 4) ** 32
        / (1 - A(1) / 4)
        for j in range(3)
    ]
    # Absolute high-frequency cost from the central chi-square factors.
    decay = A(1)
    power = A(0)
    for k in range(9):
        n = 2**k
        b = (2 * OMEGA / (n - 2 * t)) ** 2
        decay *= (1 + b) ** (-A(n) / 4)
        power += A(n) / 2 * b / (1 + b)
    assert power > 3
    for j in range(3):
        err[j] += OMEGA ** (j + 1) * decay / (power - j - 1)
        assert err[j] < A("2e-9")
    nodes = [A.legendre_p_root(16, j, weight=True) for j in range(16)]
    rows = []
    for i in range(16 * OMEGA):
        for u, weight in nodes:
            y = (2 * i + 1 + u) / 32
            c, e = cumulants(C(t, y))
            base = (c - zero[0] - C(0, x * y)).exp() * weight / 32
            variation = e - zero[1]
            rows.append((base, variation, y))
    return rows, err


def certify():
    ctx.prec = 160
    rows, inversion_error = setup()
    components = 3
    lows = []
    boxes = 0
    for i in range(16):
        left = A(i) * 3 / 100
        width = (A(47) / 100 - left).min(A(3) / 100)
        coeffs = [[A(0) for _ in range(DEGREE + 1)] for _ in range(components)]
        errors = list(inversion_error)
        for base, b, y in rows:
            v = base * (left * b).exp()
            freq = C(0, -y)
            # Exponential Taylor polynomial in lambda-left. The real part
            # of the exact coefficient b is nonpositive by exponential tilting.
            rem = abs(v) * (abs(b) * width) ** (DEGREE + 1) / factorial(DEGREE + 1)
            for j in range(components):
                errors[j] += rem * y**j
            for k in range(DEGREE + 1):
                for j in range(components):
                    coeffs[j][k] += (v * freq**j).real
                v *= b / (k + 1)
        polys = [P(c) for c in coeffs]
        stack = [(A(0), width)]
        while stack:
            lo, hi = stack.pop()
            p, q, r = [
                f(lo.union(hi)) + A(0, er.upper()) for f, er in zip(polys, errors)
            ]
            det = p * r - q * q
            if det > 0 and p > 0:
                lows.append((det / (p * p)).lower())
                boxes += 1
                continue
            assert hi - lo > A("1e-10"), (i, lo, hi, p, q, r, errors)
            mid = (lo + hi) / 2
            stack.extend(((lo, mid), (mid, hi)))
    lower = min(lows)
    assert lower > A("1.88e-7")
    print("Dyadic limit at x=23/2, 0 <= noncentrality <= 47/100")
    print("Parameter boxes:", boxes)
    print("Uniform positive lower bound for log curvature:", lower.str(6))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    certify()
