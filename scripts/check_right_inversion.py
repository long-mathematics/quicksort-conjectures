"""Check scalar estimates for tilted Fourier inversion near the beta threshold.

The note right-inversion.md proves the monotonicity and interpolation bounds
used in the scalar tests. Run with assertions enabled and python-flint.
"""

from math import factorial

from flint import arb, ctx

if not __debug__:
    raise SystemExit("Enable assertions")
ctx.prec = 180


def A(v):
    return arb(str(v))


alpha = A("12.0094953987258") + arb(0, "1e-13")
mu = (2 * alpha + 1).digamma() - (alpha + 1).digamma()
rate = mu / alpha
pref = (((2 * alpha + 1).lgamma() - (alpha + 1).lgamma()) / alpha).exp()
assert A(".056") < rate < A(".05602") and A("18.18") < pref < A("18.19")


def low(t):
    return A("18.18") * (A(".056") * t).exp() / t


def upper(t):
    return A("18.19") * (A(".05602") * t).exp() / t


def drift(w):
    return 12 * w.log() + 16


assert low(278) > 370000 and low(278) > 278**2
assert 200 * A(370000).log() / 370000 < A(".007")
assert (A("12.4") * A(370000).log() + 24) / 370000 < A(".001")
assert (13 * A(370000).log() + 16) / 370000 < A(".001")
assert (A("-.057")).exp() - A("-1.65").exp() * 278 / 248 - 2 * drift(low(278)) / low(
    278
) > A(".6")
assert 279 * (upper(279) + drift(upper(279))) < 2 * 10**8
assert 4 * (A(10**16).log() + upper(278).log() / 2) < 192
assert A(10**16) / A(2790000) > 2 * (2 * 10**8 + 279**2 + 1)
assert A(5 * 298) ** 4 < (A(192) - A("7.8") * 20).exp()


def moments(t):
    ratio = drift(low(t)) / low(t).sqrt()
    second = 2 * ((A(".029") * 9 + A("2.1") * 3 * ratio).exp() - 1) / 9
    eighth = factorial(8) * ((A(".029") * 16 + A("2.1") * 4 * ratio).exp() - 1) / 4**8
    return second, eighth


v_early, m_early = moments(297)
assert v_early < A(".68") and m_early < 4
assert 5 * 298 / low(298).sqrt() < A("1.44")
# sin(x)/x decreases for positive x in the phase range used.
assert ((A(".67") - alpha / 298) * A("1.44")).sin() / A("1.44") > A(".52")
assert (A("-.02") * 100).exp() * 100**2 + 50 * (15 * v_early + A(".03")) * 24**3 / low(
    298
).sqrt() < 16000
assert (A("-.057") * A(".007") / 2).exp() > A(".999")
assert (A("7.8") * A(".007")).exp() / (A(".999") - A("4.5") / 24) ** 4 < 3
assert A("6.045") / A("1.5") ** 2 + A(".00560") * A("1.5") ** 6 * m_early < 3
assert A("7.5") * (3 + v_early) < 28
assert 28 * 3 ** A(".75") < 64
assert (
    A(64) / (low(298).sqrt() * A(16000) ** A(".25")) + 9 / (low(298) * 298)
    < A(".04") - A(4) / 24**2
)
assert A("7.8") + A(".114") < 8
assert 46 * low(278) / (low(278) + 150) > 40
assert (A(192) - A("7.8") * (307 - 278)).exp() < A(".01")
print("Contour and envelope bounds passed.")


v, m = moments(307)
b = low(307)
E0 = 15 * v + A(".03")
qend = 512
delta_num = A("1.06") * 16001
print("Second and eighth moment upper bounds", v.str(8), m.str(8))


def errors(lo, hi):
    x = (A(".999") * lo - A("4.5")).max(A(".001"))
    delta = (
        A(1)
        .min(delta_num / x**4)
        .min((-A(".02") * x**2).exp() + 50 * E0 / (b.sqrt() * x))
    )
    second = (A("6.045") / A("1.5") ** 2 + A(".0056") * A("1.5") ** 6 * m) * delta ** A(
        ".75"
    )
    er = E0.min(A("7.5") * (second + v * delta)) + 3 * hi * delta / (b.sqrt() * 307)
    err = (er + hi**2 / 11 * (-A(".02") * lo**2).exp()) / b.sqrt()
    cross = A(157) if lo == 0 else A(157).min(625 / lo)
    return err * (25 * hi + cross)


loss = A(0)
n = 32
for j in range(n * qend):
    loss += errors(A(j) / n, A(j + 1) / n) / n
    if j + 1 == n * 20:
        print("Perturbation cost through 20", loss.str(8))
        assert loss < 34
# For q>=512, x=(.999q-4.5)>.99q, and delta < Z/q**4.
Z = delta_num / A(".99") ** 4
rem = A("7.5") * (
    (A("6.045") / A("1.5") ** 2 + A(".0056") * A("1.5") ** 6 * m) * Z ** A(".75")
    + v * Z / qend
) + 3 * Z / (b.sqrt() * 307)
# q^2 exp(-.02 q^2)/11 < 1/q^3  there, and Gamma(q)<26q.
assert A(qend) ** 5 * (-A(".02") * qend**2).exp() < 11
loss += 26 * (rem + 1) / (qend * b.sqrt())
loss += A(16001) / (5 * 308) + A(".001")
print("Total loss", loss.str(8))
assert loss < 80
assert (
    arb.pi().sqrt() / (4 * A(".031") ** A("1.5"))
    - (-A(".031") * 20**2).exp() * (A(20) + 1 / (2 * A(".031") * 20)) / (2 * A(".031"))
) > 80
assert (-A(".031") * 8**2).exp() > (E0 * 8 + A(8) ** 3 / 33) / b.sqrt()
assert (
    arb.pi().sqrt() / (4 * A(".031") ** A("1.5"))
    - (-A(".031") * 8**2).exp() * (A(8) + 1 / (2 * A(".031") * 8)) / (2 * A(".031"))
) > 34
assert 48 * (upper(308) + drift(upper(308))) < 9 * 10**7
print("Inversion and right cutoff passed.")
