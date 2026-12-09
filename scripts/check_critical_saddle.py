"""Bound the initial transform error, omitted frequencies, and signed inversion.

Use python-flint 0.9.0 and a multiprocessing environment with fork.
The companion residual check controls propagation between the initial strip and tilt 235.
"""

from argparse import ArgumentParser
from multiprocessing import get_context

from beta_transform_coefficients import coefficients, disk_polynomial
from check_tilted_tail import lower_grid, real_grid
from critical_saddle_model import Candidate
from flint import acb as C
from flint import arb as A
from flint import arb_poly as P
from flint import ctx

ctx.prec = 196
L = 64000
R = 96
SHIFT = A(".32")
scale = A(2 * L * R) / (L + R)
disk_shape = A(L - R) / (L + R)
N = 1740
A0 = A("12.0094953987258")
model = Candidate(A0)


def setup(samples):
    global bank, grid, cap, r83, ref, M83, par83
    bank = [P([A(*v) for v in row]) for row in samples]
    grid = real_grid(90)
    assert real_grid(96, 64)[-1] < 591
    cap = (A(591) + SHIFT * 96).exp()
    M83, r83 = values(C(83))
    ref = M83[2].real.mid()
    par83 = parameter_bound(C(83))
    grid83 = (
        abs(M83[2].real - ref) + 3 * max(abs(m - ref) for m in M83) + 3 * r83 + par83
    )
    assert grid83 < ref * A("1e-7")


def parameter_bound(z):
    i = int((8 * z.real).ceil().upper().unique_fmpz())
    return 6 * A("1e-30") * (grid[i] + A(".0001") * (abs(z) ** 2)).exp()


def values(z):
    q = z / (scale - disk_shape * z)
    r = abs(q)
    f = (-SHIFT * z).exp()
    return [v(q) * f for v in bank], cap * r ** (N + 1) / (1 - r) * abs(f)


def check_row(i):
    t = A(78) + A(2 * i + 1) / 4
    slope = model.deriv(t)
    Jt = model.J(t)
    j83 = model.J(A(83))
    den = ref * (Jt - j83).exp()
    r = A(".55")
    R0 = A(3)
    b = A(".354")
    n = 56
    assert b * b > A(1) / 8
    outer = A(0)
    for h in [-3, 3]:
        outer = outer.max(
            (grid[int((8 * (t + h)).unique_fmpz())] - slope * h).exp() / den
            + A("1.000001") * (model.J(t + h) - Jt - slope * h).exp()
        )
    alias = outer * (
        (r / R0) ** n / ((1 - (r / R0) ** n) * (1 - b / R0))
        + (b / R0) ** n / (1 - b / R0)
    )
    roots = [r * C(2 * A(k) / n).exp_pi_i() for k in range(n)]
    largest = A(0)
    for j in range(16):
        y = A(2 * j + 1) / 4
        peak = A(0)
        for w in roots:
            z = C(t, y) + w
            pred = (model.J(z) - j83).exp()
            v, e = values(z)
            dif = [u - m * pred for u, m in zip(v, M83)]
            mid = dif[2].mid()
            amp = abs(mid) + 3 * (max(abs(u - mid) for u in dif) + e + r83 * abs(pred))
            amp += parameter_bound(z) + par83 * abs(pred)
            peak = peak.max(amp * (-slope * w.real).exp() / den)
        largest = largest.max(peak / (1 - b / r) + alias)
    return (i, largest.upper().man_exp())


def validate(samples, jobs):
    setup(samples)
    with get_context("fork").Pool(jobs) as pool:
        rows = pool.map(check_row, range(16))
    largest = max(A(v) for i, v in rows)
    print(
        "Seed residual for central-parameter model:", largest.upper().str(9), flush=True
    )
    # Derivative in the gamma parameter, using complex tilt z as above.
    a = A0 + A(0, "1e-13")
    m = Candidate(a)
    tri = lambda x: C(x).polygamma(1).real
    dd = (2 * tri(2 * a + 1) - tri(a + 1) - m.d) / a
    lp = (2 * (2 * a + 1).digamma() - (a + 1).digamma() - m.p.log()) / a
    db = -lp + tri(a + 1) + m.d / 2 + (a + 1) * dd / 2
    bound = A(0)
    for k in range(78, 86):
        t = A(k).union(A(k + 1))
        z = C(t, A(0).union(A(8)))
        bound = bound.max(
            abs(m.p * (m.d * z).exp() / z * (lp + dd * z) - dd * z + db - 3 / (2 * z))
        )
    assert bound < 30
    # |z-83| <= sqrt(25+64) <10.
    ratio = (A("3e-11")).exp()
    eps = largest * ratio / (1 - A("1e-7")) + (ratio - 1)
    print("Seed residual relative to Mhat(t):", eps.upper().str(9), flush=True)
    assert eps < A("4.7e-9")


a = A("12.0094953987258") + A(0, "1e-13")
mu = (2 * a + 1).digamma() - (a + 1).digamma()
p = (((2 * a + 1).lgamma() - (a + 1).lgamma()) / a).exp()
d = mu / a
c = (a + 1).digamma()
gam = a.gamma()


def lam(t):
    return p * (d * t).exp() / t


def up_exp_v():
    n = A(48)
    rate = A(".085")
    total = A(0)
    for j in range(14400):
        hi = A(j + 1) / 100
        g = hi * (hi.log() - c + A(".021") + rate).max(0) + A(".0285") * hi**2
        density = hi ** (a - 1) * (-A(j) / 100).exp() / gam
        total += hi * density * (g / n).exp() / 100
    # x >= 144 through x = 12*n.
    x = A(144)
    power = a + 12
    tail = (
        ((-12 * (c - A(".021") - rate)) + power * x.log() - A(".658") * x).exp()
        / gam
        / (A(".658") - power / x)
    )
    # For v > 12 use decreasing posterior density, t<5*n.
    far = (
        25
        * n ** (a + 15)
        * 12 ** (a + 11)
        * (-12 * (c - A(".021")) - (12 - A(".0285") * 144) * n + rate * 5 * n / 2).exp()
        / gam
    )
    assert (a + 15) / 48 < 12 - A(".0285") * 144 - rate * 5 / 2
    upper = total + tail + far
    print("lambda E[v exp(.085v)] upper", upper.upper().str(9))
    assert upper < 18


def frequency_tail():
    assert lam(100) > 48 and lam(100) < 50 and 100 < 5 * lam(100)
    assert d < A(".05602") and 3 * d / 2 < A(".085")
    up_exp_v()
    kr = real_grid(65)
    klo = lower_grid(100)[800]
    U = A(10) ** 12
    assert 236 * (lam(236) + 3) + 236**2 + 4 < A(".000049") * U
    assert A(".0001") * (1 - A("117.5") / 236) > A(".00005")
    vertical = 8 * (A(4) / 3) ** 6 * 4 * U**3 * (2 * kr[400] - klo).exp()
    escape = 2 * U**3 * (130 * A(".68") + 2 * kr[520] - klo).exp()
    assert vertical + escape < A("1e-75")
    # First contact for lambda^(3/2)*H_8. For all t>=100, n/t^2 grows.
    assert d > A(3) / 100
    assert 6 * 64 * lam(100) / 100**2 > A("1.8")
    assert 18 * A(".085") < A("1.54")
    # (1+1.54/n)/(1+1.8/n) <= 1-.24/n for n>=48
    assert A(".26") > A(".24") * (1 + A("1.8") / 48)
    assert lam(235) < 50000 and A("1e-75") * 50000**3 < A(".24") * 17
    assert A(".047") * lam(100) ** A("1.5") < 17
    print(
        "lambda(100)",
        lam(100).str(8),
        "vertical and escape cost",
        (vertical + escape).upper().str(8),
    )
    print(
        "Normalized omitted integral at physical frequencies 8 and above is below 17."
    )


def signed_inversion():
    ctx.prec = 128
    a = A("12.0094953987258") + A(0, "1e-13")
    m = Candidate(a)
    # Real-curvature and cubic Taylor bounds for the model.
    lower = A(1)
    upper = A(0)
    third = A(0)
    for i in range(2 * 74, 2 * 236):
        t = (A(i) / 2).union(A(i + 1) / 2)
        n = m.p * (m.d * t).exp() / t
        for j in range(24):
            y = (A(j) / 2).union(A(j + 1) / 2)
            z = C(t, y)
            if i < 186 or j >= 16:
                assert m.second(z).real > 0
                continue
            dd = m.second(z).real / n
            d3 = abs(m.third(z)) / n
            lower = lower.min(dd)
            upper = upper.max(dd)
            third = third.max(d3)
    print(
        "saddle curvatures / lambda and absolute third derivative",
        lower.lower().str(8),
        upper.upper().str(8),
        third.upper().str(8),
    )
    assert upper < A(".057") and lower > A(".035") and third < A(".0032")
    n93 = m.p * (m.d * 93).exp() / 93
    # truncated positive Gaussian mass and integrated phase errors.
    pos = sum(
        (-(A(".057") / 2) * ((A(j + 1) / 64) ** 2)).exp()
        * ((A(j + 1) / 64) ** 3 - (A(j) / 64) ** 3)
        / 3
        for j in range(20 * 64)
    )

    def moment(k):
        return (A(k + 1) / 2).gamma() / (2 * (A(".035") / 2) ** (A(k + 1) / 2))

    phase = (A(".0032") / 6) ** 2 * moment(8) / (2 * n93)
    end = m.p * (m.d * 235).exp() / 235
    shifted = (
        (A(".0032") / 6) ** 2 * moment(8)
        + 4 * A(".0032") / 6 * moment(6)
        + 4 * moment(4)
    ) / (2 * end)
    print(
        "Positive integral, phase cost, endpoint phase cost",
        pos.lower().str(8),
        phase.upper().str(8),
        shifted.upper().str(8),
    )
    main = pos - phase.max(shifted)
    # Add the in-band transform error and separately bounded absolute tail.
    loss = A("4e-8") * end ** A("1.5") * 512 / 3
    print(
        "Max integrated defect at 4e-8, remaining margin",
        loss.upper().str(8),
        (main - loss - 17).lower().str(8),
    )
    assert main - loss - 17 > 0
    assert 48 * m.deriv(A(93)) < 1449
    assert 8 * n93.sqrt() > 20
    bb235 = (
        m.p * (m.d * 235).exp() / 235
        - 235 * m.d
        - m.p.log()
        + (a + 1).digamma()
        - 1
        - (a - 1) / 235
    )
    assert m.deriv(A(235)) + 2 > bb235 + A("1.66")
    assert main - loss - 17 * (1 + A("4e-8")) > 17
    print("Signed inversion verified for normalized transform error at most 4e-8.")
    # Divide the signed integral by an upper bound for the tilted density.
    defect = A("4e-8")
    mass = ((A.pi() / A(".07")).sqrt() + defect * 8 * end.sqrt()) / (1 - defect)
    assert mass + 17 / (64 * n93) < 7
    assert (main - loss - 17 * (1 + defect)) / (1 + defect) > 17
    # The existing inversion on [235,238] uses its q^-4 envelope and
    # signed mass at least 80-68.395. These tilts finish the requested interval.
    n238 = m.p * (m.d * 238).exp() / 238
    low238 = n238 - 238 * m.d - m.p.log() + (a + 1).digamma() - 1 - (a - 1) / 238
    assert 48 * (low238 - A(".001")) > 2100000 and n238 < 50000
    assert 10 + A(8010) / 3000 < 13 and 80 - A("68.395") > 11
    assert min(A(11) / 13, A(17) / 7) / (48**2 * 50000) > A("7.3e-9")
    print("Log curvature in the 48Y scale on [1449,2100000] is below -7.3e-9.")


def build_node(i):
    order = 1740
    ctx.prec = 14 * order + 300
    alpha = A("12.0094953987258") + A("1e-13") * (A(2 * i + 1) / 10).cos_pi()
    sequence = coefficients(alpha, order, ctx.prec)
    poly = disk_polynomial(sequence, 96, 64000, A(".32"))
    ctx.prec = 300
    rounded = [c + 0 for c in poly]
    return [(c.mid().man_exp(), c.rad().man_exp()) for c in rounded]


def verify(samples, jobs):
    validate(samples, jobs)
    frequency_tail()
    signed_inversion()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=6)
    jobs = parser.parse_args().jobs
    with get_context("fork").Pool(min(jobs, 5)) as workers:
        samples = workers.map(build_node, range(5))
    verify(samples, jobs)
