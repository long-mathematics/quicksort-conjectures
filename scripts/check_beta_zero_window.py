"""Certify the curvature of the entropy-normalized critical beta-splitting law."""

from itertools import pairwise
from math import comb, factorial

from beta_transform_coefficients import disk_polynomial
from flint import acb, arb, arb_poly, arb_series, ctx


def endpoint_moments(order):
    """Return coefficients of M(z) from the compensated Gamma recurrence."""
    ctx.prec = 10 * order + 400
    ctx.cap = order + 3
    log_gamma = arb_series([1, 1]).lgamma()
    h = list(log_gamma.derivative())
    h[0] = h[1] = arb(0)
    b = [arb(1), log_gamma[1]]
    hb = [arb(0), arb(0)]
    p = [arb(1)]
    diagonal = [arb(0), b[1]]
    for n in range(2, order + 1):
        p = (
            [arb(1)]
            + [p[j] + p[j - 1] / (n - 1) for j in range(1, n - 1)]
            + [p[-1] / (n - 1)]
        )
        hb.append(sum(h[j] * b[n - j] for j in range(2, n + 1)))
        known = sum((j + 1) * p[j + 1] * b[n - j] for j in range(1, n - 1))
        known += sum(p[j] * hb[n - j] for j in range(n - 1))
        # The child terms are symmetric about n/2.
        rhs = sum(
            diagonal[j]
            * diagonal[n - j]
            * (1 if 2 * j == n else 2)
            / comb(n - 2, j - 1)
            for j in range(1, n // 2 + 1)
        ) / (2 * (n - 1))
        b.append((rhs - known) / p[1])
        diagonal.append(sum(p[j] * b[n - j] for j in range(n)))
    return list(arb_series(b) * (-log_gamma).exp())[: order + 1]


def verify_positive_transform():
    """Lower rectangular rule for the strict supersolution on [1/4,3]."""
    cells = 512
    splits = [arb(i) / (2 * cells) for i in range(cells + 1)]
    rows = [
        (
            u,
            1 - u,
            -u * u.log() - (1 - u) * (1 - u).log(),
            1 / (2 * cells * r * (1 - r)),
        )
        for u, r in pairwise(splits[1:])
    ]
    rate = arb.pi() ** 2 / 6
    margins = []
    for i in range(64, 768):
        s = arb(i) / 256
        lower = sum(
            -(-s * entropy - 3 * (s * u).expm1() * (s * v).expm1()).expm1() * weight
            for u, v, entropy, weight in rows
        )
        margins.append(lower - (s + arb(1) / 256) * rate)
    minimum = min(x.lower() for x in margins)
    print("Real transform comparison margin", minimum.str(8), flush=True)
    assert minimum > 0


def characteristic_function(moments):
    order = len(moments) - 1
    left, right, shift = 512, 3, 19
    ctx.prec = 10 * order + 400
    transformed = disk_polynomial(moments, right, left, arb(shift))
    ctx.prec = 430
    polynomial = arb_poly([z + 0 for z in transformed])
    cap = (3 * (arb(right).exp() - 1 - right) + right * shift).exp()
    assert 3 * arb(1 + left).log() < shift
    scale = arb(2 * right * left) / (left + right)
    slope = arb(left - right) / (left + right)

    def phi(t):
        z = acb(0, t)
        w = z / (scale - slope * z)
        r = abs(w)
        assert r < 1
        error = cap * r ** (order + 1) / (1 - r)
        remainder = arb(0, error.upper())
        return polynomial(w) * (-shift * z).exp() + acb(remainder, remainder)

    return phi


def fourier_tails(phi, moments, cutoff):
    """First-contact barrier for exp(c*t) |phi(t)| outside [0,cutoff]."""
    c = arb(45) / 100
    width = arb(1) / 32
    abs_fifth_moment = 1 + factorial(6) * moments[6]
    nodes = [(1 + (arb(2 * j + 1) / 10).cos_pi()) / 2 for j in range(5)]
    bounds = []
    for i in range(32 * cutoff):
        lo = i * width
        samples = [phi(lo + width * node) for node in nodes]
        displacement = max(abs(value - samples[2]).upper() for value in samples)
        modulus = (
            abs(samples[2])
            + 3 * displacement
            + abs_fifth_moment * width**5 / factorial(5)
        )
        bounds.append((modulus * (c * (lo + width)).exp()).upper())
    seed = max(bounds[16 * cutoff :])
    barrier = (2 * seed**2).upper()
    assert barrier < seed and bounds[-1] < barrier

    # At a hypothetical first crossing, t-s can lie in the verified seed
    # interval, where its bound can exceed the exterior barrier.
    backward = arb(0)
    integral = arb(0)
    for j in range(16 * cutoff):
        lo, hi = j * width, (j + 1) * width
        backward = backward.max(bounds[-1 - j])
        if j == 0:
            assert backward < barrier
            integral += width * c * (c * width).exp() / (1 - width / cutoff)
        else:
            diff = bounds[j] * (backward / barrier).max(1) - 1
            integral += width * (
                diff.max(0) / (lo * (1 - hi / cutoff)) + diff.min(0) / hi
            )
    print("Exterior barrier coefficient", barrier.str(8), flush=True)
    print("First contact integral upper bound", integral.str(8), flush=True)
    assert integral < 0
    initial = barrier * (-c * cutoff).exp() / c
    tails = [initial]
    for j in range(1, 3):
        tails.append(initial * cutoff**j + j * tails[-1] / c)
    print("Integral tails for orders 0, 1, 2", *(v.str(8) for v in tails), flush=True)
    return tails


def verify_window(phi, moments, cutoff, tails, first, last):
    """Spatial cells are indexed in units of 1/32, including both boundaries."""
    gauss = [arb.legendre_p_root(8, k, weight=True) for k in range(8)]
    nodes = []
    for i in range(8 * cutoff):
        for root, weight in gauss:
            y = (2 * i + 1 + root) / 16
            nodes.append((y, weight * phi(y) / 16))
    # Gil-Pelaez inversion at the left edge. The apparent singularity at
    # y=0 is removable. Its 14th derivative needs one more absolute moment.
    left = arb(first) / 32
    signed_cdf = sum((weight * acb(0, -y * left).exp()).imag / y for y, weight in nodes)
    abs_moment15 = 2**14 * (1 + factorial(16) * moments[16] + abs(left) ** 15)
    cdf_error = tails[0] / cutoff + 2 * cutoff * (
        arb(1) / 16
    ) ** 14 * abs_moment15 / factorial(15)
    left_probability = arb(1) / 2 - (signed_cdf - cdf_error) / arb.pi()
    assert left_probability < arb("0.000000508")
    assert max(abs(first), abs(last)) <= 7 * 32
    moment14 = 2**13 * (moments[14] * factorial(14) + 7**14)
    errors = [
        tails[j]
        + 2 * cutoff ** (j + 1) * (arb(1) / 16) ** 14 * moment14 / factorial(14)
        + cutoff ** (j + 1) * (arb(cutoff) / 64) ** 13 / factorial(13)
        for j in range(3)
    ]
    maximum = None
    mass = arb(0)
    # Locations are represented in units of the spatial subcell width.
    score_thresholds = {-176: "-0.19", 0: "-0.4", 3072: "-1", 4608: "-2"}
    interior_scores = {}
    for i in range(first, last):
        mid = arb(2 * i + 1) / 64
        derivatives = [arb(0) for _ in range(15)]
        for y, value in nodes:
            term = value * acb(0, -y * mid).exp()
            for j in range(15):
                derivatives[j] += term.real
                term *= acb(0, -y)
        polys = [
            arb_poly([derivatives[j + k] / factorial(k) for k in range(13)])
            for j in range(3)
        ]
        for k in range(32):
            dx = arb(2 * k + 1 - 32) / 2048 + arb(0, arb(1) / 2048)
            f, df, ddf = [
                p(dx) + arb(0, e.upper()) for p, e in zip(polys, errors, strict=True)
            ]
            assert f > 0
            curvature = (ddf / f - (df / f) ** 2).upper()
            assert curvature < 0, (i, k, curvature)
            maximum = curvature if maximum is None else max(maximum, curvature)
            mass += f.lower() / 1024
            point = 32 * i + k
            if point in score_thresholds:
                interior_scores[point] = (df / f).upper()
            if i == first and k == 0:
                left_density = (f / arb.pi()).upper()
                left_score = (df / f).lower()
                assert left_score > 0
            if i == last - 1 and k == 31:
                right_score = (df / f).upper()
                assert right_score < -2
    print(
        "Certified entropy-coordinate interval",
        (arb(first) / 32).str(9),
        (arb(last) / 32).str(9),
    )
    assert maximum < arb("-0.034")
    assert mass / arb.pi() > arb("0.99945")
    assert left_score > arb("14.35") and right_score < arb("-2.15")
    assert left_density < arb("0.000008098")
    print("Upper bound for log curvature", maximum.str(8))
    print("Lower bound for interval probability", (mass / arb.pi()).lower().str(10))
    print("Upper bound for left-tail probability", left_probability.upper().str(10))
    print("Density upper bound at left endpoint", left_density.str(8))
    for index, threshold in score_thresholds.items():
        position = arb(index) / 1024
        assert interior_scores[index] < arb(threshold)
        print("Score upper bound at", position.str(9), interior_scores[index].str(8))
    print("Score lower bound at left endpoint", left_score.str(8))
    print("Score upper bound at right endpoint", right_score.str(8))


def main():
    cutoff, order = 16, 2400
    ctx.prec = 128
    verify_positive_transform()
    moments = endpoint_moments(order)
    phi = characteristic_function(moments)
    ctx.prec = 230
    print("Transform degree and frequency cutoff", order, cutoff, flush=True)
    print("Disk evaluation radius at cutoff", phi(arb(cutoff)).rad().str(6), flush=True)
    tails = fourier_tails(phi, moments, cutoff)
    verify_window(phi, moments, cutoff, tails, -84, 160)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run the verifier with assertions enabled")
    main()
