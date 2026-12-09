"""Bound the omitted second Fourier moment at positive entropy tilts.

The function certify consumes the inverse Fourier polynomials and interval
partition from check_critical_window.prove, together with that module's centers.
All bounds for the beta parameter cover its full certified critical bracket.
"""

from math import comb, factorial

from flint import arb as A
from flint import arb_poly as Poly
from flint import ctx

BETA_12_NORMALIZER = factorial(23) // factorial(11) ** 2
PARAMETER_WINDOW = ("12.0094953", "12.0094955")


def split_constants():
    a = A(PARAMETER_WINDOW[0]).union(A(PARAMETER_WINDOW[1]))
    mu = (2 * a + 1).digamma() - (a + 1).digamma()
    ratio = 4 ** (12 - a) * (2 * a).gamma() / a.gamma() ** 2 / BETA_12_NORMALIZER
    assert ratio < A("1.0005")
    assert A(2).log() - mu > A(".020")
    assert 4 ** (1 - a) * (2 * a).gamma() / a.gamma() ** 2 < 4
    return mu, ratio


def real_grid(last=80, divisions=8):
    """Upper bounds for log E exp(t Y), with positive entropy tilt t=i/divisions."""
    mu, ratio = split_constants()
    step = A(1) / divisions
    if last < 1 or divisions < 1:
        raise ValueError("invalid tilt grid")
    near = A(".005")
    assert (A(".041") / 30).sqrt() + near / 2 < A(".04")
    assert A(".68").exp() * A(".04") ** 2 / 2 < A(".47") * near

    def xlogx(x):
        return x * x.log() if x > 0 else A(0)

    power = [xlogx(step * i) for i in range(last * divisions + 1)]
    poly = Poly(
        [0] * 11 + [BETA_12_NORMALIZER * (-1) ** k * comb(11, k) for k in range(12)]
    )
    primitive = poly.integral().integral()
    grid = [near * (step * i) ** 2 for i in range(divisions + 1)]
    for i in range(divisions + 1, last * divisions + 1):
        t = step * i
        values = [primitive(A(j) / i) for j in range(i // 2 + 2)]
        endpoint = 2 * ratio * i * values[1] * (mu * t).exp()
        assert endpoint < 1
        total = A(0)
        for j in range(1, i // 2 + 1):
            weight = i * (values[j + 1] - 2 * values[j] + values[j - 1])
            total += (
                (1 if 2 * j == i else 2)
                * weight
                * (grid[j] + grid[i - j] + power[j] + power[i - j] - power[i]).exp()
            )
        grid.append((t * mu + (ratio * total).log() - (1 - endpoint).log()).upper())
    return grid


def lower_grid(last, divisions=8):
    """Lower real log-transform by positive sums on the smaller beta child."""
    mu, D = split_constants()
    a = A("12.0094955")
    h = A(1) / divisions
    G = Poly(
        [0] * 11 + [BETA_12_NORMALIZER * (-1) ** k * comb(11, k) for k in range(12)]
    ).integral()
    Lh = [A(0)] + [(h * k) * (h * k).log() for k in range(1, last * divisions + 1)]
    K = [A(0)]
    for i in range(1, len(Lh)):
        t = i * h
        total = A(0)
        for j in range(1, (i + 1) // 2):
            u = A(j) / i
            v = (A(j + 1) / i).min(A(".5"))
            w = ((4 * u * (1 - u)).log() * (a - 12)).exp() * (G(v) - G(u)) * D
            k = i - j - 1
            # H increasing on lower half. Expression xlogx at u=(j+1)/i
            # suffices except the last half cell on odd i.
            negH = Lh[j + 1] + Lh[k] - Lh[i] if 2 * (j + 1) <= i else -t * A(2).log()
            total += 2 * w * (K[j] + K[k] + negH).exp()
        # for even i also last cell indexed i/2-1 (already present)
        K.append(((t * mu + total.log()).lower().max(A(0))) if total > 0 else A(0))
    return K


def density_pieces(pol, bounds, centers):
    B = 80
    b = A("2.04")
    L = 52
    freq_tail = [
        B**2 * (-b * L).exp() * L**j / (b - A(j) / L) / (1 - 2 ** (j + 1) * A(".027"))
        for j in range(5)
    ]

    def error(j, rad):
        return (
            freq_tail[j]
            + A("2e-45") * L ** (j + 1)
            + B * factorial(68) * rad ** (68 - j) / factorial(68 - j) / b**69
        ) / A.pi()

    pieces = []
    for i, (p, _) in pol.items():
        l, r = bounds(i)
        c = centers[i]
        rad = abs(l - c).max(abs(r - c))
        count = max(4, round(float(r - l) * 8))
        for j in range(count):
            u = l + (r - l) * j / count
            v = l + (r - l) * (j + 1) / count
            deriv = p(Poly([(u + v) / 2 - c, 1])) * (1 / A.pi())
            polys = []
            for k in range(5):
                polys.append(deriv + Poly([A(0, error(k, rad))]))
                deriv = deriv.derivative()
            pieces.append((u, v, polys))
    return pieces


def transform_norms(lo, hi, pieces, grid, need_second):
    """Absolute-frequency moments 0 and 1 of the unnormalized transform."""
    s = lo.union(hi)
    bulk = [A(0) for _ in range(5)]
    edge = [A(0) for _ in range(4)]
    for i, (u, v, polys) in enumerate(pieces):
        m = (u + v) / 2
        width = (v - u) / 2
        h = s / 48
        weight = (u.union(v) * h).exp()
        endpoint = i == 0 or i + 1 == len(pieces)
        for k in range(5):
            if k == 3 and not endpoint:
                continue
            p = sum(polys[j] * (comb(k, j) * h ** (k - j)) for j in range(k + 1))
            if k < 4 and endpoint:
                z = u if i == 0 else v
                edge[k] += (z * h).exp() * abs(p(z - m)).upper() * 48 ** (k + 1)
            if k != 3:
                bulk[k] += weight * abs(p(A(0, width))).upper() * (v - u) * 48**k
    # Bound the mass outside the spatial window with the positive real mesh.
    positive = (
        min((grid[8 * k] - (k - hi) * A("1.75")) for k in range(40, 81) if k >= hi)
    ).exp()
    omitted = positive + A("3.4e-32")
    cap = grid[int((8 * hi).unique_fmpz())].exp().min(bulk[0] + omitted)
    # Three-lines bound, with a taper for absolute convergence on the strip.
    # Multiple endpoints reduce the large-frequency threshold needed by half tilts.
    U = 8192

    def remote(r, k):
        def boundary(x):
            slope = (1 - x / r) * A(".028")
            intercept = (1 - x / r) * (A(18).log() + A("1.96")) + x / r * (
                grid[8 * r] + A(".0001") * r * r
            )
            factors = [
                1 / slope,
                U / slope + 1 / slope**2,
                U**2 / slope + 2 * U / slope**2 + 2 / slope**3,
            ]
            return (intercept - slope * U).exp() * factors[k]

        return boundary(lo).max(boundary(hi))

    norms = [
        min(remote(r, k) for r in (45, 50, 55, 60, 65, 70, 75, 80) if r > hi)
        for k in range(3 if need_second else 2)
    ]
    # The integration upper bound decreases with frequency on every cell.
    # Beyond 512 integrate in intervals of width 16 for speed.
    for start, stop, step in ((0, 512, 1), (512, U, 16)):
        for x in range(start, stop, step):
            val = cap
            if x:
                outer = A(0)
                for k in range(1, 5):
                    outer += edge[k - 1] / x**k
                    if k != 3:
                        val = val.min(bulk[k] / x**k + outer + omitted)
            norms[0] += step * val
            norms[1] += step * (x + A(step) / 2) * val
            if need_second:
                norms[2] += step * (x * x + x * step + A(step**2) / 3) * val
    return [n.upper() for n in norms]


def entropy(u):
    return -u * u.log() - (1 - u) * (1 - u).log() if u > 0 else A(0)


def certify(
    pol,
    bounds,
    centers,
    *,
    last=100,
    frequencies=(35, 40, 45, 50, 55, 60, 65, 70, 75, 80, 82, 86, 90, 100),
):
    """Return (inclusive lower tilt-quarter, omitted frequency)->integral upper bound."""
    ctx.prec = 172
    assert 70 <= last <= 110
    assert min(frequencies) >= 16
    assert A(16) * A(2).log() > A("11.01")
    # For s>=8, 0.5*s*log(1+(35/s)^2) dominates a-1 up to s=23.
    # Its second derivative changes sign only at s=35. The endpoint minimum suffices.
    assert min(A(s) / 2 * (1 + (A(35) / s) ** 2).log() for s in (8, 23)) > A("11.01")
    mu, ratio = split_constants()
    delta = A(2).log() - mu
    mesh = real_grid()
    mgf_lower = lower_grid(last)
    pieces = density_pieces(pol, bounds, centers)
    h0 = {}
    h1 = {}
    h2 = {}
    last_second = 64 if min(frequencies) < 35 else 32
    for i in range(15, last + 1):
        norms = transform_norms(A(i) / 2, A(i + 1) / 2, pieces, mesh, i <= last_second)
        h0[i], h1[i] = norms[:2]
        if len(norms) == 3:
            h2[i] = norms[2]

    def product(s, S):
        i = int((2 * s).floor().unique_fmpz())
        j = max(i + 1, int((2 * S).ceil().unique_fmpz()))
        return max(h0[k] for k in range(i, j)) * max(h1[k] for k in range(i, j))

    def upper_source(i, omega):
        s = A(i) / 4
        S = s + A(1) / 4
        v = 4 if A(omega) ** 2 >= 2 * S * S else 4 * (A(4) / 3) ** 6
        return (2 * v * (-delta * s).exp() * product(s / 2, S / 2)).upper()

    # Unnormalized vertical sources cancel the large child's transform denominator.
    n = 512
    child_rows = {}
    for i in range(64, last * 4):
        t = A(i) / 4
        T = t + A(1) / 4
        row = []
        for j in range(n // 2):
            u = A(j) / n
            v = A(j + 1) / n
            s = t * (1 - v)
            S = T * (1 - u)
            weight = 2 * ratio / n * BETA_12_NORMALIZER * (v * (1 - v)) ** 11
            target = int((8 * T * v).ceil().unique_fmpz())
            coefficient = (
                weight * (T * mu - t * entropy(u) + mesh[target]).exp()
            ).upper()
            first = int((4 * s).floor().unique_fmpz())
            after = int((4 * S).ceil().unique_fmpz())
            row.append((coefficient, first, max(first + 1, after)))
        child_rows[i] = row
    result = {}
    for omega in frequencies:
        # A larger terminal tilt gives a nonexpanding phase at smaller frequencies.
        stop = 128 if omega < 35 else 64
        passes = 40 if omega < 35 else 12
        vertical = {i: upper_source(i, omega) for i in range(stop, last * 4)}
        base = {i: h2[i // 2] for i in range(stop // 2, stop)}
        prev = base | vertical
        for i in range(194, last * 4):
            result[i, omega] = A("1e1000")
        for k in range(2, passes + 1):
            cur = base.copy()
            for i in range(stop, last * 4):
                T = A(i + 1) / 4
                rho = (1 + (omega / T) ** 2) ** (-6)
                child = sum(
                    c * max(prev[k] for k in range(lo, hi))
                    for c, lo, hi in child_rows[i]
                )
                cur[i] = (vertical[i] + rho * child).upper()
                if i < 194:
                    continue
                frac = A(omega) ** 2 / (T * T + omega**2)
                exponent = 12 * k * frac - 3
                if exponent <= 0:
                    continue
                residual = A(omega) ** 3 * (1 + (omega / T) ** 2) ** (-6 * k) / exponent
                total = residual + cur[i] * (-mgf_lower[2 * i]).exp()
                result[i, omega] = result[i, omega].min(total.upper())
            prev = cur
    assert all(v < A("1e999") for v in result.values())
    return result
