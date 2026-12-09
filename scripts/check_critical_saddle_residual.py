"""Certify the Volterra defect of the critical right saddle model on a strip.

See notes/critical-saddle-residual.md. Run with python-flint 0.9.0 and assertions.
"""

from argparse import ArgumentParser
from multiprocessing import get_context

from beta_transform_coefficients import coefficients
from check_tilted_tail import real_grid
from critical_saddle_model import COEFFICIENTS, Candidate
from flint import acb as C
from flint import acb_poly as Q
from flint import arb as A
from flint import ctx

SMALL_MOMENTS = None
QUADRATURE = []
SERIES_ORDER = 52


def setup():
    global SMALL_MOMENTS, QUADRATURE, alpha, d, pref, c, gamma_a, chebyshev
    ctx.prec = 2300
    samples = []
    for i in range(5):
        alpha_i = A("12.0094953987258") + A("1e-13") * (A(2 * i + 1) / 10).cos_pi()
        samples.append(coefficients(alpha_i, 107, 2300))
    ctx.prec = 160
    moments = []
    for col in zip(*samples, strict=True):
        ref = col[2].mid()
        moments.append(ref + A(0, 3 * max(abs(v - ref).upper() for v in col)))
    SMALL_MOMENTS = Q(moments[2:])
    alpha = A("12.0094953987258") + A(0, "1e-13")
    model = Candidate(alpha)
    d, pref, c, gamma_a = model.d, model.p, (alpha + 1).digamma(), alpha.gamma()
    chebyshev = Q(list(model.h))
    QUADRATURE = []
    rule = [A.legendre_p_root(72, j, weight=True) for j in range(72)]
    lo = A(1) / 64
    while lo < 160:
        hi = min(A(160), lo * 5 / 4)
        for node, weight in rule:
            x = (lo + hi + (hi - lo) * node) / 2
            logx = x.log()
            measure = (hi - lo) * weight / 2 * ((alpha - 1) * logx - x).exp() / gamma_a
            QUADRATURE.append((x, logx, measure))
        lo = hi


def exponent_series(z):
    n = pref * (d * z).exp() / z
    slopes = chebyshev(Q([(2 * z - 317) / 171, -A(2) / 171]))
    dc, fact, pw = C(1), C(1), 1 / z
    f = [C(0)]
    h = [-c - (alpha + 1) / 2 * (d - pw) - slopes[0]]
    for j in range(1, SERIES_ORDER + 1):
        fact *= (-d) / j
        dc = dc / z + fact
        f.append(-dc / (j + 1))
        h.append(
            ((-d if j == 1 else 0) + pw / j + (alpha + 1) * pw / (2 * z) - slopes[j])
            / (j + 1)
        )
        pw /= z
    return n, 1 / n, Q(f), Q(h)


def defect_at(z):
    n, inv, f, h = exponent_series(z)
    total = C(0)
    for x, logx, weight in QUADRATURE:
        v = x * inv
        g = x * f(v) + v * (logx + h(v))
        value = n * g.expm1() + g.exp() * x * v * SMALL_MOMENTS(v)
        total += weight * value
    return total


def disk(k):
    center = C(88 + 4 * (k // 2), 2 + 4 * (k % 2))
    top = A(0)
    for j in range(128):
        z = center + 4 * C(A(2 * j) / 128).exp_pi_i()
        top = top.max(abs(defect_at(z)).upper())
    assert top < A("2.96e-10"), (k, top)
    return top.upper().str(16)


def scalar_checks():
    assert d > A(".056") and d < A(".05602") and pref > A("18.18") and pref < A("18.19")
    assert A("2.52") < c < A("2.53")
    assert sum(abs(A(b)) * 3**j for j, b in enumerate(COEFFICIENTS)) < A(".89")
    deriv = [A(0)] * len(COEFFICIENTS)
    # Derivative Chebyshev coefficients, followed by the chain rule.
    for j in reversed(range(1, len(COEFFICIENTS))):
        deriv[j - 1] = 2 * j * A(COEFFICIENTS[j]) + (
            deriv[j + 1] if j + 1 < len(deriv) else 0
        )
    deriv[0] /= 2
    assert sum(abs(b) * 3**j for j, b in enumerate(deriv)) * 2 / 171 < A(".038")
    assert (A(2) * ((A(317) / 2 - 60) ** 2 + 34**2).sqrt() / 171) < A(4) / 3
    # Real transform cap on the radius-20 disk.
    assert real_grid(20, 8)[-1] < A(3).log()
    assert A(".041") * (35 * (1 + A(20) / 15).log() - 20) < A(3).log()
    # Outer z disks (radius 16), sample z disks (radius 4).
    for t, y, goal in [(72, 22, "13.6"), (84, 10, "23.7"), (86, 8, "25.9")]:
        assert A("18.18") * (A(".056") * t).exp() / A(t * t + y * y).sqrt() > A(goal)
    assert A("18.19") * (A(".05602") * 252).exp() / 252 < 100000

    # Exponent bounds use |1-exp(-dw)| <= d|w| and |log(1-w/z)|
    # <= |w/z|/(1-|w/z|) whenever Re w>=0.
    def g_over_x(min_n, min_z, max_v, log_gap):
        b = A(max_v)
        return (A(".05602") + 1 / A(min_z)) * b / (2 * (1 - b / min_z)) + (
            A(log_gap)
            + A(".05602") * b / 2
            + b / (2 * (min_z - b))
            + (alpha + 1) / 2 * (A(".05602") + 1 / (min_z - b))
            + A(".89")
        ) / A(min_n)

    assert g_over_x("13.6", 72, "11.77", "2.57") < A(".84")
    assert g_over_x("13.6", 72, ".074", "6.70") < 1
    assert 100000 * (3 * A(".16") ** (-alpha) + 1 + 3 * A(1).exp()) < A(38).exp()
    assert g_over_x("23.7", 84, "8.78", "2.9") < A(".54")
    assert g_over_x("23.7", 84, ".043", "7.6") < 1
    # On the x-circles, Re x>=.5 hi, |x|<=1.3 hi, hi<=160.
    exponent = (A(".54") * A("1.3") - A(".5")) * 160
    assert (
        100000
        * 208 ** (alpha - 1)
        / gamma_a
        * (3 * exponent.exp() + 1 + 3 * A(1).exp())
        < A(97).exp()
    )
    assert 2 * 160 * A(97).exp() * A(4) ** (-144) / (1 - A(1) / 4) < A("1e-38")
    # Series truncation on real quadrature nodes (|v|<6.76).
    assert 160 / A("23.7") < A("6.76") and A("6.76") / 84 < A(".081")
    assert (160 * (A(14).exp() + 2) + 20) * A(".081") ** 53 / (1 - A(".081")) < A(
        "1e-48"
    )
    # Parameter interpolation and degree-107 node remainders for M(v).
    assert 6 * A("1e-30") * 3 * (A(".0001") * 7**2).exp() + 9 * (A(7) / 20) ** 108 / (
        1 - A(7) / 20
    ) < A("3e-29")
    # Max of x^(a-1)*exp(-.46*x)/Gamma(a) on the positive half-line.
    peak = (((alpha - 1) / A(".46")).log() - 1) * (alpha - 1)
    assert (peak.exp() / gamma_a).max(A(1).exp()) * 100000 * 160 * A("4e-29") < A(
        "1e-17"
    )
    assert 100000 * (A(3) * A(1).exp() + 1) * (A(1) / 64) ** alpha / (
        alpha * gamma_a
    ) < A("1e-23")
    assert 100000 * 160 ** (alpha - 1) * A(-160).exp() / gamma_a / (
        1 - (alpha - 1) / 160
    ) < A("1e-41")
    # Alias bound on each square of half-width 2 and circumscribed radius sqrt(8).
    q = A(8).sqrt() / 16
    alias = A(38).exp() * (
        q**128 / (1 - q) + (A(1) / 4) ** 128 / (1 - A(4) ** (-128)) / (1 - q)
    )
    assert alias < A("1e-48")
    assert A(2).sqrt() * (A("2.96e-10") + A("2e-17")) + alias < A("4.19e-10")
    # Convert from |lambda(t+iy)| to lambda(t), then compare to the error slope.
    assert (1 + (A(8) / 86) ** 2).sqrt() * (A("4.19e-10") + A("2e-12")) < A("4.24e-10")
    assert A("1.00001") * A("4.24e-10") + A("2e-12") < 4 * A("1.2e-10")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=8)
    args = parser.parse_args()
    setup()
    scalar_checks()
    with get_context("fork").Pool(args.jobs) as workers:
        bounds = list(workers.imap(disk, range(76)))
    print("Positive-tilt residual disks verified", len(bounds))
    print("Maximum radial quadrature bound", max(A(v).upper() for v in bounds).str(12))
    print("Uniform bound on the scaled analytic defect 4.19e-10")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable interval assertions")
    main()
