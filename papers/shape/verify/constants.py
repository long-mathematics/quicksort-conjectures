"""Outward checks for numerical margins in the two analytic tails."""

from flint import arb as A, ctx

ctx.prec = 100


def gauss(c, k=2):
    # Integral on the positive half-line of x^k exp(-c x^2 / 2).
    v = (A.pi() / (2 * c)).sqrt()
    for j in range(1, k, 2):
        v *= j / c
    return v


def short(c, end):
    # Integration by parts and the Gaussian tail bound
    return gauss(c) - (-c * end**2 / 2).exp() * (end / c + 1 / (c**2 * end))


c = A("1.417")
assert (6 * (c / 32).sqrt()).erfc() < A(".08")
assert (16 * (c / 32).sqrt()).erfc() < A(".000003")
assert A("1.15") / (c + A("1.15") / 26) > A(".785")
assert (-A(".000048")).exp() + A(".000003") * A("2.624").exp() < 1
assert short(A(".564"), 8 * A(".84")) > A("2.95")
v = A(".062")
b = A(".462")
cost = (v * gauss(b, 4) + v.sqrt() / 40 * gauss(b, 6) + gauss(b, 8) / 6400) / 2
assert cost < A("2.02")
assert 2 * (gauss(A(".46199")) - gauss(b)) < A(".001")
q = 8 * A(".84")
x = q * q * 64 / (42 + 19 * 64)
assert q**3 / (1 + x) ** 5 / (10 * x / (1 + x) - 3) < A(".20")
print("Left tail margins passed.")
m = A(204)
assert A(".91") * (1 - (-A(".1")).exp()) * 10 - A(".41") / m > A(".86")
assert A(".84") * (1 - (-A(1)).exp()) - A(".41") / m > A(".52")


def remainder(rate):
    return (-rate / 10).exp() * (1 / (10 * rate) + 1 / rate**2)


assert 2 * ((A(".8") * m).log() - 1 + A.const_euler()) / (A(".8") ** 2 * m) + A(
    ".000001"
) + 6 * m * remainder(A(".52") * m - 11) < A(".074")
assert 2 * m * m * (1 / (A(".86") * m - 2) ** 2 + remainder(A(".52") * m - 2)) < 3
assert short(A("1.01"), A(6)) > A("1.23")
assert gauss(A(".76"), 8) * A("1.01") ** 2 / (72 * m) < A(".032")
assert A(".13") / A(".16") * (gauss(A(".60")) - gauss(A(".76"))) < A(".655")
assert 216 * (-A("10.8")).exp() < A(".005")
assert 17 * (2 * A(6.5).exp() / A(6.5)) ** A("1.5") * A("1.1e-7") < A(".006")
print("Right tail margins passed.")
