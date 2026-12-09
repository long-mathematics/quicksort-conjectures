"""Certify small cutoff errors for positive-tilt inversion, in entropy units.

Call certify(bank[86], grid, omitted, jobs) after building the real-parameter
transform polynomials in check_critical_right_finite.py. The real grid is
indexed in eighths, with the finite inversion's finer upper mesh subsampled.
"""

from multiprocessing import get_context

from check_tilted_tail import BETA_12_NORMALIZER, entropy, lower_grid, split_constants
from flint import acb as C
from flint import arb as A
from flint import arb_poly as Poly
from flint import ctx

LIMITS = {6: ".382", 7: ".087", 8: ".047", 10: ".043", 12: ".039"}
POLYNOMIALS = []
GRID = []


def seed(i):
    """Absolute integral from each cutoff to 35 on the ith half-tilt strip."""
    ctx.prec = 208
    t = A(2 * i + 1) / 4
    radius = 86
    left = 4000
    order = min(len(p) for p in POLYNOMIALS) - 1
    assert order >= 1152
    scale = A(2 * radius * left) / (radius + left)
    shift = A(left - radius) / (left + radius)
    d = A(".21")
    cap = (GRID[8 * radius] + d * radius).exp()
    exponent = GRID[int((8 * (t + 1)).unique_fmpz())] + A(".0001") * (
        (t + 1) ** 2 + 37**2
    )
    parameter_error = 6 * exponent.exp() * A("1e-30")

    def value(z):
        q = z / (scale - shift * z)
        r = abs(q)
        assert r < 1
        multiplier = (-d * z).exp()
        truncation = 3 * cap * r ** (order + 1) / (1 - r) * abs(multiplier)
        values = [p(q) * multiplier for p in POLYNOMIALS]
        ref = values[2].mid()
        error = (
            3 * max(abs(u - ref).upper() for u in values) + truncation + parameter_error
        )
        return ref, error

    def real_value(s):
        ref, error = value(C(s))
        return ref.real + A(0, error)

    step = A(1) / 2
    left_m = real_value(t - step)
    mid_m = real_value(t)
    right_m = real_value(t + step)
    assert min(left_m, mid_m, right_m) > 0
    slope_low = 2 * (mid_m / left_m).log().lower()
    slope_high = 2 * (right_m / mid_m).log().upper()
    center = (slope_low + slope_high) / 2
    # Centering the transform on its tilted mean controls real displacements.
    outer = A(3)
    circle = A(".9")
    interior = A(".56")
    n = 48
    assert interior**2 > A(5) / 16
    mgf_cap = (
        max(
            GRID[int((8 * (t - outer)).unique_fmpz())] + outer * center,
            GRID[int((8 * (t + outer)).unique_fmpz())] - outer * center,
        ).exp()
        / mid_m
    )
    alias = mgf_cap * (
        (circle / outer) ** n / ((1 - (circle / outer) ** n) * (1 - interior / outer))
        + (interior / outer) ** n / (1 - interior / outer)
    )
    points = [circle * C(2 * A(k) / n).exp_pi_i() for k in range(n)]
    normalize = ((slope_high - slope_low) / 8).exp()
    total = A(0)
    result = {}
    for j in reversed(range(min(LIMITS), 35)):
        y = A(j) + step
        maximum = A(0)
        for w in points:
            ref, error = value(C(t, y) + w)
            maximum = maximum.max((abs(ref) + error) * (-center * w.real).exp() / mid_m)
        modulus = normalize * (maximum / (1 - interior / circle) + alias)
        total += modulus * (j * j + j + A(1) / 3)
        if j in LIMITS:
            result[j] = total.upper().man_exp()
    return i, result


def continuation():
    """Check the stopping inequality above the verified seed strip."""
    ctx.prec = 178
    mu, ratio = split_constants()
    low = lower_grid(100)
    high_frequency = A(10) ** 5
    slope = A(".028") * (1 - A(65) / 75)
    intercept = max(GRID[600] + A(".0001") * 75**2, A(18).log() + A("1.96"))
    primitives = [
        1 / slope,
        high_frequency / slope + 1 / slope**2,
        high_frequency**2 / slope + 2 * high_frequency / slope**2 + 2 / slope**3,
    ]
    for k, primitive in enumerate(primitives):
        assert high_frequency ** (k + 1) / (k + 1) + (
            intercept - slope * high_frequency
        ).exp() * primitive < 2 * high_frequency ** (k + 1)
    split = 65
    n = 512
    for i in range(77 * 4, 100 * 4):
        t = A(i) / 4
        upper = A(i + 1) / 4
        escape = A(0)
        for j in range(n // 2):
            u = A(j) / n
            v = A(j + 1) / n
            if t * (1 - v) > split:
                continue
            weight = 2 * ratio / n * BETA_12_NORMALIZER * (v * (1 - v)) ** 11
            small = GRID[int((8 * upper * v).ceil().unique_fmpz())]
            large = GRID[
                int((8 * (upper * (1 - u)).min(A(split))).ceil().unique_fmpz())
            ]
            escape += (
                weight
                * (upper * mu - t * entropy(u) + small + large - low[2 * i]).exp()
            )
        half = GRID[int((4 * upper).ceil().unique_fmpz())]
        vertical = (
            8
            * (A(4) / 3) ** 6
            * 4
            * high_frequency**3
            * ((mu - A(2).log()) * t + 2 * half - low[2 * i]).exp()
        )
        for cutoff, limit in LIMITS.items():
            contraction = (1 + (cutoff / upper) ** 2) ** (-6)
            assert vertical + contraction * escape * 2 * high_frequency**3 < (
                1 - contraction
            ) * A(limit)


def certify(bank, grid, omitted, jobs=4):
    """Return cutoff -> uniform error for the full critical bracket, 65<=t<=100."""
    global POLYNOMIALS, GRID
    GRID = grid
    assert len(bank) == 5 and len(grid) > 8 * 86
    ctx.prec = 230
    POLYNOMIALS = [Poly(row) for row in bank]
    with get_context("fork").Pool(jobs) as workers:
        for i, row in workers.imap(seed, range(130, 154)):
            remainder = max(omitted[2 * i, 35], omitted[2 * i + 1, 35])
            for cutoff, value in row.items():
                assert A(value) + remainder < A(LIMITS[cutoff])
    continuation()
    return {cutoff: A(limit) for cutoff, limit in LIMITS.items()}
