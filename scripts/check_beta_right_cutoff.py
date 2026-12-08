"""Check scalar estimates in the explicit right cutoff proof.

See notes/beta-right-cutoff.md. The analytic inequalities and monotonicity
reductions are in the note. This check only covers their scalar estimates.
Decimal constants are entered into Arb as strings.
"""

from math import factorial as fac

from flint import arb, ctx

ctx.prec = 192


def A(x):
    return arb(str(x))


def exp(x):
    return A(x).exp()


def log(x):
    return A(x).log()


def sqrt(x):
    return A(x).sqrt()


def l(t):
    return 15 * (A(".055") * t).exp() / t


def u(t):
    return 20 * (A(".057") * t).exp() / t


def D(v):
    return 12 * v.log() + 16


def H(x):
    return -x * x.log() - (1 - x) * (1 - x).log()


if not __debug__:
    raise SystemExit("Enable assertions")
mu = sum(A(1) / j for j in range(13, 25))
assert mu > A(".67") and mu + A(".01") / 12 < A(".68")
assert A(".67") / A("12.01") > A(".055") and A(".68") / 12 < A(".057")
assert A(fac(23)) * A(24) ** A(".02") / fac(11) ** 2 < 2 * 10**7
assert (A(fac(24)) / fac(12) / A(13) ** A(".01")) ** (1 / A("12.01")) > 15
assert (A(fac(24)) * A(25) ** A(".02") / fac(12)) ** (A(1) / 12) < 20
assert log(2) < A(".694")
assert A(".68") * A(".024") * 2 < A(".033")
assert (A(".033") + A(".5") * A(".6") ** 2) * exp(".408") / 2 < A(".47")
assert H(A(".22")) > A(".52") and H(A(".12")) > A(".36")
assert (1 - 2 * A(".22")) / (A(".22") * A(".78")) > A("3.25")
assert 4 * 10**7 * A(".172") ** 11 / (11 * A("3.25")) < A(".0044")
assert (A(".16") * A(".6") - A(".34") * A(".6") ** 2).exp() + A(".0044") * exp(
    "1.36"
) < 1
assert 4 * 10**7 * A(".12") ** 12 / 12 < A(".00003")
assert exp("-.2") + A(".00003") * exp("8.16") < 1
print("Constants and compact tilt checks passed.")
assert l(217) > 10**4 and l(229) > 19000 and l(300) > 700000
assert l(229) * 4 > 229**2 and l(300) > 300**2
assert 200 * log(19000) / 19000 < A(".11") and 200 * log(700000) / 700000 < A(".004")
assert exp("-.684") - (log(19000) + 1) / 19000 > A(".49")
assert A(".49") - 15 / A(19000) > A(".48")
assert A(".48") - 8 / A(19000) > A(".47")
assert A(13) * 14 / A(".24") ** A("14.01") < 10**12
assert 200 * A(".057") * exp(".00627") < 12
assert (A("12.4") * log(700000) + 24) / 700000 < A(".001")
assert (13 * log(700000) + 16) / 700000 < A(".001")
assert A("12.01") / A(".999") ** A("13.01") + A(".0001") < 13
assert A("12.01") * A("13.01") / A(".999") ** A("14.01") + A(".0001") < 165
assert 12 * A(".999") ** 2 / A("1.001") ** A("13.01") > 11
assert D(l(390)) / l(390).sqrt() < A(".027")
assert A(".057") * (A(".057") * 4 / l(390).sqrt()).exp() < A(".058")
assert (A(".029") * 16 + A("2.1") * A(".027") * 4).exp() < A("2.01")
assert 2 * A("1.01") / 16 < A(".15") and 24 * A("1.01") / 256 < A(".12")
print("Real-tilt and moment checks passed.")
assert exp("-.057") - exp("-1.65") * 398 / 368 - 2 * D(l(398)) / l(398) > A(".6")
assert (A(".67") - A("12.01") / 398).sin() > A(".57")
assert A(".57") / 13 > A(".04") and A(".68") / 11 < A(".062")
assert (A(".15") * 165 + A(".01")) / 11 + 3 / A(398) < A("2.4")
assert exp("-.000114") > A(".999")
assert (4 * A(400) + 2) / l(400).sqrt() < A(".98")
assert A(".97") ** 2 * A(".02") > A(".018")
assert A(120) / (A(".97") * A(".999")) < 130
assert (A("-.018") * 40**2).exp() + 130 / (40 * l(400).sqrt()) < A(".001")
assert A(4) / 9 + A(".12") * 9 / 12 < A(".535")
assert A(".535") + A(".15") * sqrt(".001") < A(".56")
assert A(".28") * 165 / 11 < 5 and A(".28") * 165 * sqrt(130) / 11 < 60
assert 60 * sqrt(2) * 50 < 4300
assert A(100) ** 2 * exp(-2) < 1400
assert 120 * 80**3 / l(400).sqrt() < 5400
assert (
    A(80) ** 4 * (A("-.015") * 80**2).exp()
    + 250 * 80**3 / l(400).sqrt() * (A("-.00225") * 80**2).exp()
    < 1
)
assert A(".015") * exp(".21") < A(".05")
assert A(".05") ** 2 + A(".00003") * A(".05") * exp(".021") < A(".05")
assert 800 * (u(800) + D(u(800))) < 17 * 10**20 and u(400) < 4 * 10**8
assert 4 * (log(10**26) + log(4 * 10**8) / 2) < 300
assert A("6.2") * 13 < 81
assert A(15) * l(400) / (l(400) + 96) > 10
print("Contour, centered derivative and bootstrap checks passed.")


def bound(b, x):
    return (-(b * x * x)).exp() * (x + 1 / (2 * b * x)) / (2 * b)


assert arb.pi().sqrt() / (4 * A(".031") ** A("1.5")) - bound(A(".031"), 20) > 80
assert bound(A(".02"), 20) < A(".2")
assert A("2.4") * 20**4 / 4 + A(20) ** 6 / 198 < 420000
assert bound(A(".015"), 80) + 250 / (2 * A(".00225") * l(470).sqrt()) * (
    A("-.00225") * 80**2
).exp() < A(".01")
assert l(470) > 537 * 10**7
v = l(470)
Q = A(4 * 470)
loss = (
    1
    + 805000 / v.sqrt()
    + 7300 * Q ** A("1.5") / v ** A(".75")
    + 1100 * Q**2 / v
    + 10001 / Q
)
assert loss < 50 and 48 * (u(470) + D(u(470))) < 10**12
print("Inversion loss upper estimate", loss.str(13))
assert (A("-.031") * 64).exp() * 8**3 / 3 - 420000 / v.sqrt() > 0
assert D(l(230)) / l(230).sqrt() < 1 and D(l(300)) / l(300).sqrt() < A(".21")
assert 2 * ((A(".029") + A("2.1")).exp() - 1) < 18
assert 2 * ((A(".029") + A("2.1") * A(".21")).exp() - 1) < 2
assert 45000**2 + 18 * u(230) + 2 < 21 * 10**8
for t, p, V in [
    (230, 45000, 21 * 10**8),
    (300, 18 * 10**5, 33 * 10**6),
    (390, 24 * 10**7, 48 * 10**7),
    (470, 184 * 10**8, 276 * 10**7),
]:
    assert u(t) + D(u(t)) < p
    if t == 300:
        assert 18 * u(t) < V
    if t == 390:
        assert 2 * u(t) < V
    if t == 470:
        assert A(".15") * u(t) < V
    assert 48 * (p + t * V) < 7 * 10**13
print("Original and Gaussian right cutoff checks passed.")
