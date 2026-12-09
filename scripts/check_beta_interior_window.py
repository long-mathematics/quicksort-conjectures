"""Prove a pointwise curvature bound for every real symmetric beta shape in [1,2]."""

from argparse import ArgumentParser
from math import comb, factorial
from multiprocessing import get_context

from beta_fractional_split import (
    CHECK,
    NA,
    M,
    N,
    T,
    build,
    chebs,
    check,
    generate,
    init,
    roots,
    unpack,
)
from flint import acb as C
from flint import acb_mat as CM
from flint import acb_poly as CP
from flint import arb as A
from flint import arb_mat as AM
from flint import ctx


def trial_table(data, ts):
    """Evaluate the phase-corrected trial, retaining all shape coefficients."""
    ctx.prec = 680
    c = CM(unpack(data))
    out = []
    for block in range(0, len(ts), 96):
        t = ts[block : block + 96]
        ctx.prec = 600
        rows = [chebs(2 * (v / T).root(M) - 1, N) for v in t]
        phase = [C(0, -4 * v * (v / T).log()).exp() for v in t]
        ctx.prec = 164
        product = CM(AM(rows)) * c.transpose()
        out.extend(
            [[product[i, k] * ph for k in range(NA)] for i, ph in enumerate(phase)]
        )
    return out


def bounds(data, delta):
    """Certify the exponential envelope from T to infinity by a first crossing."""
    h = A(1) / 16
    ctx.prec = 680
    zs = roots(25)
    ts = [h * (i + x) for i in range(16 * T) for x in zs]
    table = trial_table(data, ts)
    mod = []
    for i in range(16 * T):
        vals = table[i * 25 : (i + 1) * 25]
        mid = vals[12]
        dis = max(sum(abs(v - z) for v, z in zip(row, mid)).upper() for row in vals)
        # Orthogonality bounds the Chebyshev Lebesgue constant by sqrt(49)=7.
        err = (7 * 2 + 1) * delta * (1 + ((i + 1) * h) ** 2)
        interp = 2 * A("2.3") * (10 * h / 4) ** 25
        mod.append(
            min(A(1), (sum(abs(z) for z in mid) + 7 * dis + err + interp).upper())
        )
    rate = A(1) / 2
    limit = A(1) / 64
    upper = [(s * (rate * (i + 1) * h).exp()).upper() for i, s in enumerate(mod)]
    back = list(upper)
    for i in reversed(range(len(back) - 1)):
        back[i] = max(back[i], back[i + 1])
    cost = (
        sum(
            max(b, limit) * max(d, limit)
            for b, d in zip(back[: len(back) // 2], reversed(back))
        )
        * 3
        * h
        / T
    )
    assert cost < limit and upper[-1] < limit
    tail0 = limit * (-rate * T).exp() / rate
    tails = [tail0, tail0 * (T + 1 / rate), tail0 * (T**2 + 2 * T / rate + 2 / rate**2)]
    ceilings = ["1.93e-7", "5e-6", "1.31e-4"]
    assert all(actual < A(bound) for actual, bound in zip(tails, ceilings))
    print("Fourier tail integral bounds for orders 0, 1, 2:", *ceilings, flush=True)
    derivative_bound = (
        sum(h * ((i + 1) * h) ** 2 * b for i, b in enumerate(mod)) + A(ceilings[2])
    ) / A.pi()
    assert derivative_bound < 4
    print("Global upper bound on absolute second density derivative: 4", flush=True)
    return ceilings


ORDER = 32
CELLS = 32


def basis():
    """Bernstein controls of each Chebyshev mode restricted to each shape panel."""
    ctx.prec = 220
    n = NA - 1
    panels = []
    for i in range(CELLS):
        v = CP([A(2 * i) / CELLS - 1, A(2) / CELLS])
        ps = [CP([1]), v]
        for _ in range(2, NA):
            ps.append(2 * v * ps[-1] - ps[-2])
        panels.extend(
            [
                [
                    sum(
                        p[k].real * comb(j, k) / comb(n, k)
                        for k in range(min(j + 1, len(p)))
                    )
                    for p in ps
                ]
                for j in range(NA)
            ]
        )
    return AM(panels)


def start(data):
    global ts, wt, ctab, bs
    ctx.prec = 720
    nodes = [A.legendre_p_root(16, j, weight=True) for j in range(16)]
    ts = [(i + (1 + z) / 2) / 16 for i in range(16 * T) for z, w in nodes]
    wt = [w / 32 for i in range(16 * T) for z, w in nodes]
    ctab = CM(trial_table(data, ts))
    bs = basis()


def central(pair):
    """Enclose the slope-adjusted curvature on one closed spatial interval."""
    ix, denominator, tails = pair
    radius = A(1) / (2 * denominator)
    ctx.prec = 126
    xc = A(ix) / denominator
    z = [w * C(0, -x * xc).exp() for x, w in zip(ts, wt)]
    step = [C(0, -x * radius) for x in ts]
    rows = [z]
    for j in range(1, ORDER + 3):
        rows.append([c * t / j for c, t in zip(rows[-1], step)])
    prod = CM(rows) * ctab
    vals = (
        AM([[prod[j, k].real for k in range(NA)] for j in range(ORDER + 3)])
        * bs.transpose()
    )
    delta = A("7e-15")
    errors = []
    for j in range(3):
        e_quad = (
            2
            * T ** (j + 1)
            * A("2.3")
            * ((abs(xc) + radius) / 10).exp()
            * (A(5) / 16) ** 30
        )
        e_trial = delta * (A(T) ** (j + 1) / (j + 1) + A(T) ** (j + 3) / (j + 3))
        e_series = (
            2 * A(T) ** (j + 1) * (T * radius) ** (ORDER + 1) / factorial(ORDER + 1)
        )
        errors.append(e_quad + e_trial + e_series + A(tails[j]))
    c = A(1) / 40
    worst = None
    for panel in range(CELLS):
        idx = panel * NA + NA // 2
        v0 = vals[0, idx]
        s = (
            A(round(float(vals[1, idx] / (v0 * radius)) * 16)) / 16
            if abs(v0) > A("1e-20")
            else A(0)
        )
        margin = errors[2] + 2 * abs(s) * errors[1] + (s * s + c) * errors[0]
        for k in range(panel * NA, (panel + 1) * NA):
            coef = [
                vals[q + 2, k] * (q + 2) * (q + 1) / radius**2
                - 2 * s * vals[q + 1, k] * (q + 1) / radius
                + (s * s + c) * vals[q, k]
                for q in range(ORDER + 1)
            ]
            for m in range(8):
                w = A((2 * m - 7) / 8, 0.125)
                upper = A(0)
                for z in reversed(coef):
                    upper = upper * w + z
                n = (upper + margin).upper()
                worst = n if worst is None else max(worst, n)
    # The last small cell meets the bulk grid at its center. Count only its left half.
    short_cell = denominator == 16 and ix == -26
    integrals = [
        A((-1) ** q if short_cell else (1 + (-1) ** q)) / (q + 1)
        for q in range(ORDER + 1)
    ]
    width = radius if short_cell else 2 * radius
    areas = [
        radius * sum(vals[q, k] * v for q, v in enumerate(integrals))
        - width * errors[0]
        for k in range(CELLS * NA)
    ]

    def endpoint_score(disp, sign):
        lower = min(
            (
                sign
                * sum(
                    vals[q + 1, k] * (q + 1) / radius * disp**q
                    for q in range(ORDER + 1)
                )
            ).lower()
            for k in range(CELLS * NA)
        )
        return bool(lower > errors[1])

    assert worst < 0
    if denominator == 16 and ix == -33:
        assert endpoint_score(-1, 1)
    if ix == 16:
        assert endpoint_score(1, -1)
    return [int((area * 10**9).lower().floor().unique_fmpz()) for area in areas]


def main(jobs):
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    mp = get_context("fork")
    with mp.Pool(jobs) as pool:
        data = build(pool.map(generate, range(NA)))
    ctx.prec = 240
    ellipse_norm = sum(
        2**k * sum(abs(z) for z in row) for k, row in enumerate(unpack(data))
    )
    assert ellipse_norm < 8
    print("Weighted norm of trial coefficients < 8", flush=True)
    init(data)
    with mp.Pool(jobs) as pool:
        sample = pool.map(check, range(4 * CHECK))
    residual, anchor = map(max, zip(*sample))
    assert residual <= 30000 and anchor <= 4000
    print(
        "Split and anchor grid error ceilings in units of 1e-24:",
        residual,
        anchor,
        flush=True,
    )
    tails = bounds(data, A("7e-15"))
    start(data)
    with mp.Pool(jobs) as pool:
        rows = pool.map(
            central,
            [(k, 4, tails) for k in range(-6, 17)]
            + [(k, 16, tails) for k in range(-33, -25)],
        )
    print(
        "Passed all 31 spatial intervals and all 32 shape panels; curvature < -1/40.",
        flush=True,
    )
    print(
        "Derivative strictly positive at -67/32 and strictly negative at 33/8.",
        flush=True,
    )
    mass = min(map(sum, zip(*rows))) / (A(10) ** 9 * A.pi())
    assert mass > A(9745) / 10000
    print(
        "Lower bound on probability inside: ",
        int((10000 * mass).lower().floor().unique_fmpz()),
        "/ 10000",
        sep="",
        flush=True,
    )


if __name__ == "__main__":
    args = ArgumentParser(description=__doc__)
    args.add_argument("--jobs", type=int, default=4)
    main(args.parse_args().jobs)
