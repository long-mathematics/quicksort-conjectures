"""Check the uniform bound for the exponentially tilted right mean."""

from check_tilted_tail import real_grid
from flint import arb as A
from flint import ctx


def check():
    ctx.prec = 120
    alpha = A("12.0094953987258") + A(0, "1e-13")
    c = (alpha + 1).digamma()
    gamma = alpha.gamma()
    d = ((2 * alpha + 1).digamma() - (alpha + 1).digamma()) / alpha
    pref = (((2 * alpha + 1).lgamma() - (alpha + 1).lgamma()) / alpha).exp()
    lam = lambda t: pref * (d * t).exp() / t
    assert A(".055") < d < A(".057") and lam(45) > 4
    assert lam(70) > 12 and 70 < 10 * lam(70)
    assert real_grid(12)[96] < A(".24")
    assert 2 * 90**14 * (-A(90)).exp() / gamma / (1 - A(14) / 90) < A(".001")
    assert A(".057") * 6 * (A(".057") / 2).exp() < A("1.66") - A("1.30")

    # n*expm1(g/n) decreases with n, which is at least 12.
    total = A(0)
    for j in range(100, 14400):
        x = (A(j) / 100).union(A(j + 1) / 100)
        g = x * (x.log() - c + A(".021")) + A(".0285") * x * x - A("1.30") * x.min(A(6))
        density = ((alpha - 1) * x.log() - x).exp() / gamma
        total += 12 * (g / 12).expm1() * density / 100
    assert total.upper() < A("-.77")

    # For 144<=x<=12*n we have g<=x*x and g/n<=12*(log(x)-c+.021)+.342*x.
    x = A(144)
    remainder = (-12 * (c - A(".021")) + (alpha + 13) * x.log() - A(".658") * x).exp()
    remainder /= gamma * (A(".658") - (alpha + 13) / x)
    # The tilted smaller-child density decreases for v>=12.
    n = A(12)
    far = (
        A(5).log()
        + (alpha + 11) * n.log()
        - gamma.log()
        - 12 * (c - A(".021"))
        + (alpha + 14) * n.log()
        - (12 - A(".0285") * 144) * n
    ).exp()
    assert (alpha + 14) / 12 < 12 - A(".0285") * 144
    upper = total.upper() + remainder + far
    assert upper < A("-.77")
    print("Gamma residual on [1,144] upper bound", total.upper().str(10))
    print("Scaled gamma and smaller-child tails", remainder.str(10), far.str(10))
    print("Scaled normalization residual upper bound", upper.str(10))
    print("Right saddle mean envelope passed.")

    # On 70<=s<=236 the finite-range logarithmic slope is sharper.
    slope = A(".0518")
    assert d - A(1) / 236 < slope and (alpha - 1) / 70**2 < d
    assert -70 * d - pref.log() + c - 1 + A("1.66") < 0

    def variance_ratio(t):
        h = 2 / lam(t).sqrt()
        assert h < 1
        return A(1) / 2 * (
            ((2 * slope) * (slope * h).exp()).exp() * (1 + (A("1.661") * h).exp()) / 2
            - 1
        )

    # E_0 Y^2 < 2. The two squared half variables are monotone in opposite directions.
    l = lam(71)
    tiny = 48 * (l + 71 * (l * l + l * variance_ratio(71) + 2))
    assert tiny < 10**6
    print("Positive-contact coordinate upper below tilt 71", tiny.upper().str(10))
    for start, end, cap in [
        (71, 170, 6000000),
        (170, 210, 10000000),
        (210, 225, 18000000),
        (225, 235, 30000000),
    ]:
        pos = 48 * lam(end) * (1 + end * variance_ratio(start))
        assert pos < cap
        print(
            "Positive-contact coordinate upper on tilts",
            start,
            end,
            pos.upper().str(10),
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
