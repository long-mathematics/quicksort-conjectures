"""Rule out independent convolution comparisons in both standard normalizations."""

from math import factorial

from beta_transform_coefficients import coefficients
from flint import arb as A
from flint import arb_series as S
from flint import ctx

ORDER = 14
BITS = 600


def check():
    ctx.prec = BITS

    def mean_entropy(a):
        return (2 * a + 1).digamma() - (a + 1).digamma()

    def moment_ratios(a, b):
        numerator = S(coefficients(a, ORDER, BITS))
        target = coefficients(b, ORDER, BITS)
        scale = mean_entropy(a) / mean_entropy(b)
        scaled = S([v * scale**j for j, v in enumerate(target)])
        return [
            factorial(ORDER) * (numerator / denominator)[ORDER]
            for denominator in (S(target), scaled)
        ]

    near_one = moment_ratios(A(1), A("1.001"))
    assert A("-.000082198") < near_one[0] < A("-.000082196")
    assert A("-.000123994") < near_one[1] < A("-.000123991")
    for name, val in zip(("Y", "X"), near_one):
        print("a=1, b=1.001,", name, "comparison:", val.str(13))

    center = A("12.0094953987258")
    radius = A("1e-13")
    count = 5
    values = []
    for i in range(count):
        node = (A(2 * i + 1) / (2 * count)).cos_pi()
        values.append(moment_ratios(A(12), center + radius * node))

    # Cauchy's bound in the transform coordinate on |z|=1, uniform on
    # the parameter ellipse of radius rho. See notes/beta-split-order.md.
    majorant = 2 * factorial(ORDER)
    rho = A(10) ** 6
    ellipse_radius = radius * (rho + 1 / rho) / 2
    assert ellipse_radius < A(".02")
    assert abs(A(12) - center) < A(".02")
    assert mean_entropy(center) - A(".003") * ellipse_radius > mean_entropy(A(12))
    assert A("1.01") / A(".99") < 2
    alias_error = 4 * majorant * rho ** (-count) / (1 - 1 / rho)
    bounds = [("-4.163e-15", "-4.160e-15"), ("-4.285e-15", "-4.282e-15")]
    for name, samples, (lo, hi) in zip(("Y", "X"), zip(*values), bounds):
        ref = samples[count // 2].mid()
        spread = max(abs(val - ref).upper() for val in samples)
        enclosure = ref + A(0, (3 * spread + alias_error).upper())
        assert A(lo) < enclosure < A(hi)
        print("a=12, b in the critical bracket,", name, "comparison, enclosed between")
        print(enclosure.lower().str(13), "and", enclosure.upper().str(13))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    check()
