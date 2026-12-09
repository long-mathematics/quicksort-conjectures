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


def verify_positive_transform(cells, scale, first, last):
    """Lower rectangular rule for the strict supersolution on this tilt panel."""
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
    for i in range(first, last):
        s = arb(i) / scale
        lower = sum(
            -(-s * entropy - 3 * (s * u).expm1() * (s * v).expm1()).expm1() * weight
            for u, v, entropy, weight in rows
        )
        margins.append(lower - (s + arb(1) / scale) * rate)
    minimum = min(x.lower() for x in margins)
    print("Real transform comparison margin", minimum.str(8), flush=True)
    assert minimum > 0


def characteristic_function(moments):
    order = len(moments) - 1
    ctx.prec = 10 * order + 400
    left, right = 4096, arb(7) / 2
    shift = (1 + arb(2).log() ** 2 * left).log()
    transformed = disk_polynomial(moments, right, left, shift)
    ctx.prec = 430
    polynomial = arb_poly([z + 0 for z in transformed])

    # The radius-four raw Taylor estimate sharpens the positive endpoint cap.
    raw = arb_poly([z + 0 for z in moments])
    disk_maximum = (3 * (arb(4).exp() - 5)).exp()
    assert (4 * (1 + 4 * arb(2).log() ** 2).log()).exp() < disk_maximum
    real_upper = raw(right) + disk_maximum * (right / 4) ** (order + 1) / (
        1 - right / 4
    )
    assert real_upper.log() < 30
    print("Upper bound for log M(7/2)", real_upper.log().upper().str(10), flush=True)
    cap = (30 + right * shift).exp()
    scale = 2 * right * left / (left + right)
    slope = (left - right) / (left + right)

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
    abs_ninth_moment = 1 + factorial(10) * moments[10]
    nodes = [(1 + (arb(2 * j + 1) / 18).cos_pi()) / 2 for j in range(9)]
    bounds = []
    for i in range(32 * cutoff):
        lo = i * width
        samples = [phi(lo + width * node) for node in nodes]
        displacement = max(abs(value - samples[4]).upper() for value in samples)
        modulus = (
            abs(samples[4])
            + 5 * displacement
            + abs_ninth_moment * width**9 / (factorial(9) * 2**17)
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
    gauss = [arb.legendre_p_root(12, k, weight=True) for k in range(12)]
    nodes = []
    for i in range(8 * cutoff):
        for root, weight in gauss:
            y = (2 * i + 1 + root) / 16
            nodes.append((y, weight * phi(y) / 16))

    def left_probability(position):
        # Gil-Pelaez inversion. Its apparent singularity is removable.
        signed = sum((w * acb(0, -y * position).exp()).imag / y for y, w in nodes)
        moment = 2**22 * (1 + factorial(24) * moments[24] + abs(position) ** 23)
        error = tails[0] / cutoff + 2 * cutoff * (
            arb(1) / 16
        ) ** 22 * moment / factorial(23)
        return (arb(1) / 2 - (signed - error) / arb.pi()).upper()

    probability = left_probability(arb(first) / 32)
    assert probability < arb("5.493e-13")
    # Retain the earlier interval's separately reported tail and score bounds.
    assert left_probability(-arb(21) / 8) < arb("5.08e-7")
    assert max(abs(first), abs(last)) <= 7 * 32
    moment22 = 2**21 * (moments[22] * factorial(22) + 7**22)
    errors = [
        tails[j]
        + 2 * cutoff ** (j + 1) * (arb(1) / 16) ** 22 * moment22 / factorial(22)
        + cutoff ** (j + 1) * (arb(cutoff) / 64) ** 19 / factorial(19)
        for j in range(3)
    ]
    maximum = None
    mass = arb(0)
    # Locations are represented in units of the spatial subcell width.
    score_thresholds = {-176: "-0.19", 0: "-0.4", 3072: "-1", 4608: "-2"}
    interior_scores = {}
    for i in range(first, last):
        mid = arb(2 * i + 1) / 64
        derivatives = [arb(0) for _ in range(21)]
        for y, value in nodes:
            term = value * acb(0, -y * mid).exp()
            for j in range(21):
                derivatives[j] += term.real
                term *= acb(0, -y)
        polys = [
            arb_poly([derivatives[j + k] / factorial(k) for k in range(19)])
            for j in range(3)
        ]
        # The choice of slope is free: the curvature identity holds for every
        # fixed integer. Center before interval evaluation to retain cancellation.
        slope = round(float((derivatives[1] / derivatives[0]).mid()))
        score_poly = polys[1] - slope * polys[0]
        second_poly = polys[2] - 2 * slope * polys[1] + slope**2 * polys[0]
        score_error = errors[1] + abs(slope) * errors[0]
        second_error = errors[2] + 2 * abs(slope) * errors[1] + slope**2 * errors[0]
        for k in range(32):
            dx = arb(2 * k + 1 - 32) / 2048 + arb(0, arb(1) / 2048)
            f = polys[0](dx) + arb(0, errors[0].upper())
            df = polys[1](dx) + arb(0, errors[1].upper())
            assert f > 0
            gp = score_poly(dx) + arb(0, score_error.upper())
            gpp = second_poly(dx) + arb(0, second_error.upper())
            curvature = (gpp / f - (gp / f) ** 2).upper()
            assert curvature < 0, (i, k, curvature)
            maximum = curvature if maximum is None else max(maximum, curvature)
            mass += f.lower() / 1024
            point = 32 * i + k
            if point in score_thresholds:
                interior_scores[point] = (df / f).upper()
            if point == -21 * 128:
                assert df / f > arb("14.35") and f / arb.pi() < arb("8.098e-6")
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
    assert maximum < arb("-0.1124")
    assert mass / arb.pi() > arb("0.99945")
    assert left_score > arb("27.07") and right_score < arb("-2.15")
    assert left_density < arb("1.69e-11")
    print("Upper bound for log curvature", maximum.str(8))
    print("Lower bound for interval probability", (mass / arb.pi()).lower().str(10))
    print("Upper bound for left-tail probability", probability.str(10))
    print("Density upper bound at left endpoint", left_density.str(8))
    for index, threshold in score_thresholds.items():
        position = arb(index) / 1024
        assert interior_scores[index] < arb(threshold)
        print("Score upper bound at", position.str(9), interior_scores[index].str(8))
    print("Score lower bound at left endpoint", left_score.str(8))
    print("Score upper bound at right endpoint", right_score.str(8))


def main():
    cutoff, order = 24, 2400
    ctx.prec = 128
    verify_positive_transform(512, 256, 64, 768)
    verify_positive_transform(2048, 64, 192, 256)
    moments = endpoint_moments(order)
    phi = characteristic_function(moments)
    ctx.prec = 230
    print("Transform degree and frequency cutoff", order, cutoff, flush=True)
    print("Disk evaluation radius at cutoff", phi(arb(cutoff)).rad().str(6), flush=True)
    tails = fourier_tails(phi, moments, cutoff)
    verify_window(phi, moments, cutoff, tails, -104, 160)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run the verifier with assertions enabled")
    main()
