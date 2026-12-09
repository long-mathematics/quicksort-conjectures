"""Validated split recursion on a finite frequency window for symmetric beta splits."""

from beta_transform_coefficients import coefficients
from flint import acb as C
from flint import acb_mat as CM
from flint import acb_poly as CP
from flint import arb as A
from flint import arb_mat as AM
from flint import ctx

N = 256
M = 8
T = 24
NA = 48
BITS = 14 * N + 400
SCALE = 2**112


def roots(n):
    return [(1 + (A(2 * i + 1) / (2 * n)).cos_pi()) / 2 for i in range(n)]


def mid(v):
    return C(v.real.mid(), v.imag.mid())


def midpoint_poly(p):
    return CP([mid(c) for c in p])


def dct(n):
    c = [(A(i) / (2 * n)).cos_pi() for i in range(4 * n)]
    return AM(
        [
            [
                (1 if k == 0 else 2) * c[(k * (2 * j + 1)) % (4 * n)] / n
                for j in range(n)
            ]
            for k in range(n)
        ]
    )


def chebs(w, n):
    v = [A(1), w]
    for _ in range(2, n):
        v.append(2 * w * v[-1] - v[-2])
    return v


def weights(a):
    """Beta integrals for powers i/M, j/M of the two child weights."""

    def ratios(alpha, length):
        g = [(alpha + A(i) / M).gamma() / alpha.gamma() for i in range(M)]
        for i in range(M, length):
            g.append(g[i - M] * (alpha + A(i - M) / M))
        return g

    return ratios(a, N), [1 / b for b in ratios(2 * a, 2 * N - 1)]


def split(p, ws):
    """Integrate the product of two fractional-power polynomials exactly."""
    g, h = ws
    prod = CP([p[i] * x for i, x in enumerate(g)]) ** 2
    return CP([prod[i] * x for i, x in enumerate(h)])


def quant(z):
    """Choose exact dyadic real and imaginary coefficients for the trial."""

    def single(x):
        return int((x.mid() * SCALE).mid().floor().unique_fmpz())

    return (single(z.real), single(z.imag))


def generate(j):
    """Produce trial values; only the subsequent residual verification is used as proof."""
    ctx.prec = BITS
    a = 1 + roots(NA)[j]
    y = roots(N)
    t = [T * r**M for r in y]
    mu = (2 * a + 1).digamma() - (a + 1).digamma()
    ws = weights(a)
    moments = coefficients(a, 88, BITS)
    raw = CP([c * 4**k * C(0, 1) ** k for k, c in enumerate(moments)])
    refphase = [C(0, 4 * M * tt * r.log()).exp() for tt, r in zip(t, y)]
    pin = [mid(raw(tt) * ph) if tt < 1 else None for tt, ph in zip(t, refphase)]
    phase = [C(0, 4 * mu * tt).exp() for tt in t]
    vals = [
        z if z is not None else mid(ph * (-16 * moments[2] * tt**2).exp())
        for tt, ph, z in zip(t, refphase, pin)
    ]
    for _ in range(100):
        p = midpoint_poly(CP.interpolate(y, vals, algorithm="fast"))
        v = split(p, ws).evaluate(y, algorithm="fast")
        new = [z if z is not None else mid(ph * g) for z, ph, g in zip(pin, phase, v)]
        err = max(abs(v - w).upper() for v, w in zip(new, vals))
        vals = new
        if err < A("1e-32"):
            break
    return [quant(z) for z in vals]


def build(raw):
    """Form tensor Chebyshev coefficients from the candidate values."""
    ctx.prec = 260
    yc = dct(N)
    ac = dct(NA)
    z = CM([[C(A(r) / SCALE, A(i) / SCALE) for r, i in row] for row in raw])
    c = CM(ac) * z * CM(yc.transpose())
    return [[quant(c[k, j]) for j in range(N)] for k in range(NA)]


def unpack(data):
    return [[C(A(r) / SCALE, A(i) / SCALE) for r, i in row] for row in data]


def monomial(c):
    # Series in the first-kind Chebyshev polynomials at 2*y-1.
    v = CP([-2, 4])
    lo = CP([])
    hi = CP([])
    for coeff in reversed(c[1:]):
        lo, hi = v * lo - hi + coeff, lo
    return CP([-1, 2]) * lo - hi + c[0]


def param_poly(c, a):
    # Use extra precision since monomial coefficients can be large.
    ctx.prec = BITS
    v = chebs(2 * a - 3, NA)
    coeff = [sum(s * r[j] for s, r in zip(v, c)) for j in range(N)]
    return monomial(coeff)


def ev(p, grid):
    # Batching avoids the precision loss of a high-degree subproduct tree.
    return [
        w
        for i in range(0, len(grid), 128)
        for w in p.evaluate(grid[i : i + 128], algorithm="fast")
    ]


CHECK = 112


def init(data):
    """Prepare shared grids before forking the residual checker."""
    global \
        trial_coefficients, \
        residual_nodes, \
        residual_frequencies, \
        anchor_nodes, \
        shape_nodes, \
        anchor_frequencies, \
        anchor_phases
    ctx.prec = BITS
    trial_coefficients = unpack(data)
    residual_nodes = roots(1024)
    residual_frequencies = [T * y**M for y in residual_nodes]
    y0 = (A(1) / (8 * T)).root(M)
    sgrid = roots(256)
    anchor_nodes = []
    for v in range(12):
        h = y0 / 2 ** (v + 1)
        anchor_nodes.extend(h * (1 + w) for w in sgrid)
    h = y0 / 2**12
    anchor_nodes.extend(h * w for w in sgrid)
    anchor_frequencies = [T * y**M for y in anchor_nodes]
    anchor_phases = [
        C(0, 4 * M * t * y.log()).exp()
        for y, t in zip(anchor_nodes, anchor_frequencies)
    ]
    shape_nodes = roots(CHECK)


def check(idx):
    """Check the split residual and low-frequency anchor at one real shape node."""
    ctx.prec = BITS
    panel, j = divmod(idx, CHECK)
    a = 1 + (panel + shape_nodes[j]) / 4
    mu = (2 * a + 1).digamma() - (a + 1).digamma()
    p = param_poly(trial_coefficients, a)
    q = split(p, weights(a))
    lhs = ev(p, residual_nodes)
    rhs = ev(q, residual_nodes)
    start = ev(p, anchor_nodes)
    ctx.prec = 180
    residual_error = max(
        abs(v - C(0, 4 * mu * t).exp() * w).upper()
        for t, v, w in zip(residual_frequencies, lhs, rhs)
    )
    mom = coefficients(a, 32, 280)
    pc = CP([v * 4**k * C(0, 1) ** k for k, v in enumerate(mom[:-1])])
    trunc = abs(mom[-1]) * (A(1) / 2) ** 32
    anchor_error = (
        max(
            abs(v - b * pc(t)).upper()
            for v, b, t in zip(start, anchor_phases, anchor_frequencies)
        )
        + trunc
    )
    # Preserve an outward integer upper bound for each residual_nodes.
    return [
        int((x * 10**24).upper().ceil().unique_fmpz())
        for x in (residual_error, anchor_error)
    ]
