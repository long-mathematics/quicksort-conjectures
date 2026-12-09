"""Certify spatial intervals by inversion on positive exponential tilts.
See notes/critical-right-finite.md for the error estimates. Only python-flint
and the standard library are required. Run on a platform supporting fork.
"""

from argparse import ArgumentParser
from multiprocessing import get_context

import check_critical_window as window
from beta_transform_coefficients import coefficients, disk_polynomial
from check_tilted_frequency_seed import certify as small_cutoffs
from check_tilted_tail import certify, real_grid
from flint import acb as C
from flint import arb as A
from flint import arb_poly as P
from flint import ctx

L = 4000
COUNT = 5
LAST = 93
ORDER = 1740
grid = []
bank = {}
omitted = {}


def settings(t):
    if t <= 70:
        return 65, (70 if t <= 55 else 75 if t <= 62 else 80)
    if t <= 79:
        return 35, 86
    if t <= 83:
        return 25, 90
    if t <= 87:
        return 25, 93
    return 8, 96


def disk_parameters(right):
    if right == 96:
        return 64000, A(".32")
    return L, A(".21")


def near_parameter(i):
    ctx.prec = 14 * ORDER + 300
    a = A("12.0094953987258") + A("1e-13") * (A(2 * i + 1) / (2 * COUNT)).cos_pi()
    seq = coefficients(a, ORDER, ctx.prec)
    return build_sample(seq)


def build_sample(seq):
    out = {}
    for right in sorted({settings(t)[1] for t in range(49, LAST + 1)}):
        ctx.prec = 14 * ORDER + 300
        left, shift = disk_parameters(right)
        poly = disk_polynomial(seq, right, left, shift)
        ctx.prec = 320
        rounded = [z + 0 for z in poly]
        out[right] = [(v.mid().man_exp(), v.rad().man_exp()) for v in rounded]
    return out


def complex_bounds():
    delta = A("5.1e-8")
    assert LAST <= 100
    edge = A(".0005")
    beta_factor = (1 + A(".051") ** 2 / 11**2).sqrt()
    cost = beta_factor * A(".7").exp() * A(".002") / 2
    cost += A("1.0001") * A(".01") * (A(".53") + A(".7").exp() * A(".002").sqrt())
    cost += A("1.0001") * A(".01") ** 2 * A(".7").exp() / 16
    assert cost < A(".01")
    assert 4 * 10**7 * (A(".68") * 100).exp() * edge**12 / 12 < A(".01")
    saving = 2 * A(".0001") * edge * (1 - edge)
    assert saving * 200**2 < A(".01")
    assert delta**2 / (2 * 11**2) + A(".003") * delta < A(".99") ** 2 * saving

    # Negative real endpoint of every disk after the shift.
    for right in (86, 96):
        left, shift = disk_parameters(right)
        assert (
            A(".041") * ((left + 15) * (1 + A(left) / 15).log() - left) < shift * left
        )


def check_cell(t):
    """Certify second Fourier derivatives for a contiguous block of positions."""
    Y, R = settings(t)
    pol = [P(row) for row in bank[R]]
    N = len(bank[R][0]) - 1
    ctx.prec = 300
    left, d = disk_parameters(R)
    a = A(2 * R * left) / (R + left)
    p = A(left - R) / (left + R)
    M = (grid[8 * R] + d * R).exp()

    def values(z):
        q = z / (a - p * z)
        r = abs(q)
        assert r < 1
        power = r ** (N + 1)
        reflected = 1 / q.conjugate()
        fac = (-d * z).exp()
        values = [(v(q) - power**2 * v(reflected)) * fac for v in pol]
        return values, M * power * abs(fac)

    val, e = values(C(t))
    norm = val[2].real.mid()
    assert norm > 0
    # Neighboring parameter interpolation error. Use full analytic majorant
    # exp(K_upper(t)+.0001*abs(z)^2) while retaining a common node normalizer.
    # K_upper(t) loaded from the uniform positive mesh by the final verifier.
    upper = grid[8 * t]
    eps = 6 * (upper + A(".0001") * (t * t + Y * Y)).exp() * A("1e-30") / norm

    def spread(v, err):
        ref = v[2].mid()
        rad = 3 * max(abs(z - ref).upper() for z in v) + 3 * err
        return ref / norm + C(A(0, rad / norm + eps), A(0, rad / norm + eps))

    normball = spread(val, e).real
    assert normball > 0

    # Approximate means choose integer endpoints. Coverage is checked below.
    def endpoint(s):
        q = s / (a - p * s)
        raw = pol[2](q)
        return int(
            (48 * (pol[2].derivative()(q) / raw * a / (a - p * s) ** 2 - d))
            .mid()
            .floor()
            .unique_fmpz()
        )

    l = endpoint(A(t) - A(1) / 2)
    h = endpoint(A(t) + A(1) / 2)
    nodes = [A.legendre_p_root(16, j, weight=True) for j in range(16)]
    freq = []
    weighted = []
    for i in range(4 * Y):
        for g, w in nodes:
            y = (2 * i + 1 + g) / 8
            value, er = values(C(t, y))
            z = spread(value, er)
            freq.append(y)
            weighted.append(z * y * y * w / 8)
    # Cauchy on each radius-one frequency disk, degree 31.
    boundary = (grid[8 * (t - 1)] + A(h) / 48).max(grid[8 * (t + 1)] - A(l) / 48)
    err = 2 * Y * ((Y + 1) ** 2) * boundary.exp() / norm * A(1) / 8**32 / (1 - A(1) / 8)
    xv = A(2 * l + 1) / 96
    halfwidth = A(1) / 96
    inc = [C(0, -y / 48).exp() for y in freq]
    phases = [C(0, -y * xv).exp() for y in freq]
    # Enclose x dependence via integral Lipschitz bound for the quadrature sum.
    err += sum(abs(z) * y for z, y in zip(weighted, freq)) * halfwidth
    lower = A("1e50")
    for j in range(l, h):
        lower = lower.min(sum((z * w).real for z, w in zip(weighted, phases)) - err)
        phases = [v * w for v, w in zip(phases, inc)]
    remainder = omitted[4 * t, Y] * normball.upper()
    assert lower > remainder, (t, lower, remainder)
    return t, l, h, Y, lower.lower().str(8), remainder.upper().str(8)


def check(data, jobs):
    global grid, omitted
    pol, bounds = window.prove(data)
    cutoffs = tuple(sorted({settings(t)[0] for t in range(49, LAST + 1)} - {8}))
    omitted = certify(
        pol, bounds, window.centers, last=max(70, LAST + 1), frequencies=cutoffs
    )
    ctx.prec = 300
    grid = real_grid(96, 64)[::8]
    complex_bounds()
    with get_context("fork").Pool(min(COUNT, jobs)) as pool:
        samples = pool.map(near_parameter, range(COUNT))
    report(samples, jobs)


def report(samples, jobs):
    global bank
    bank = {
        r: [[A(l, rad) for l, rad in sample[r]] for sample in samples]
        for r in samples[0]
    }
    extra = small_cutoffs(bank[86], grid, omitted, jobs)
    for t in range(88, LAST + 1):
        omitted[4 * t, 8] = extra[8]
    with get_context("fork").Pool(min(LAST - 48, jobs)) as pool:
        rows = pool.map(check_cell, range(49, LAST + 1))
    print(
        "tilt, spatial lower and upper, frequency cutoff, central lower bound, tail upper bound"
    )
    previous = None
    for t, lo, hi, y, central, tail in rows:
        assert lo < hi and (previous is None or previous == lo)
        print(t, lo, hi, y, central, tail)
        previous = hi
    assert rows[0][1] <= 84
    print("Strict log curvature verified on", rows[0][1], rows[-1][2])
    x = A(rows[-1][2]) / 48
    log_probability = min(grid[8 * t] - t * x for t in range(49, LAST + 1))
    exponent = int((-log_probability / A(10).log()).floor().unique_fmpz())
    assert log_probability < -exponent * A(10).log()
    print(f"Probability above the verified right endpoint is below 10^(-{exponent}).")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=6)
    jobs = parser.parse_args().jobs
    window.setup()
    with get_context("fork").Pool(min(6, jobs)) as pool:
        data = pool.map(window.sample, range(6))
    check(window.reduce(data, jobs), jobs)
