"""Interval calculations accompanying the finite right continuation at the beta threshold."""

from math import factorial

from flint import arb, ctx

if not __debug__:
    raise SystemExit("Run with assertions enabled")
ctx.prec = 100


def A(x):
    return arb(str(x))


def n(t):
    return A("18.18") * (A(".056") * t).exp() / t


def N(t):
    return A("18.19") * (A(".05602") * t).exp() / t


def budget(t):
    return 8000 + (38 - A(".8") * (t - 185)).exp()


def h(n):
    return 200 * n.log() / n


alpha = A("12.0094953987258") + arb(0, "1e-13")
mu = (2 * alpha + 1).digamma() - (alpha + 1).digamma()
c = (alpha + 1).digamma()
assert A(".67") < mu < A(".68")
assert A(".056") < mu / alpha < A(".05602")
assert (
    A("18.18")
    < (((2 * alpha + 1).lgamma() - (alpha + 1).lgamma()) / alpha).exp()
    < A("18.19")
)
# Finite strip seed, and the vertical gap from the real mean envelope.
assert 311 * (N(311) + 3) < 8 * 10**8
assert 4 * (A(10**16).log() + N(310).log() / 2) < 192
assert A(10**16) / (311 * 10000) > 2 * (8 * 10**8 + 311**2 + 1)
assert N(185) ** 2 * 185**4 < A(38).exp() - 10
assert A("-.057").exp() - 2 * A("-1.65").exp() - A(5) / n(160) > A(".55")
assert (A(".056") * 160 + 5) / n(160) < A(".03")
assert 2 * 10**7 * 16 * (192 - A(".5") * n(160)).exp() < A(-200).exp()
# Smaller child moment comparison for n>=n(185)>3000.
w = A(3000)
assert n(185) > w
assert h(w) < A(".54")
# For x<=100 the upper rate is at least .9956 even including e^{8v}.
loss = (A(100).log() - c + A(".021") + A(".0285") * 100 + 8) / w
assert loss < A(".0044") and loss - 8 / w < A(".002")
# On 100<=x<=200log n use the following looser bound.
X = 200 * w.log()
assert (X.log() - c + A(".021") + A(".0285") * X + 8) / w < A(".021")
# Exponentially weighted tails x>200log n are <n^-30 (auxiliary derivation in note).
assert A(".24") ** (-alpha - 2) * alpha * (alpha + 1) < 10**12
assert w ** (-46) * 10**12 < w ** (-30) / 2
for j, shape in [(1, alpha + 1), (2, alpha + 2)]:
    factor = alpha if j == 1 else alpha * (alpha + 1)
    tail = factor / A(".979") ** shape * (2**shape) * (-A(".979") * 50).exp()
    up = factor / (A(".9956") if j == 1 else A(".998")) ** shape + tail + w ** (j - 30)
    assert up < (13 if j == 1 else 165)
assert (alpha / A("1.003") ** (alpha + 1)) * ((-1 / A(1).exp() / w).exp()) * (
    1 - 2 ** (alpha + 1) * (-w * 185 / 4).exp()
) > 11


# First-contact and finite difference constants.
def moment(t, k, j):
    m = n(t)
    s = A(k) / m.sqrt()
    H = (
        (A(".0285") * (A(".057") * s).exp() * k * k).exp()
        * (1 + (A("1.661") * s).exp())
        / 2
    )
    return factorial(j) * (H - 1) / k**j


V = moment(200, 2, 2)
M = moment(200, 10, 8)
assert V < A(".075") and M < A(".008")
assert (A(".8") * h(n(202))).exp() / (
    (-A(".057") * h(n(202)) / 2).exp() - A(6) / 27
) ** 4 < A("3.7")
assert A("7.5") * (A("6.045") / 4 + A(".0056") * 64 * M + V) * A("3.7") ** A(".75") < 33
assert A("1.45") ** 2 * 6 > 13 * A(".914") + A(".5")
assert 2 * 10**7 * 16 * (192 + A(".057") * 309 - A(".5") * n(185)).exp() < 1 / N(309)
assert (A("-.057") * 12).exp() - (w.log() + 12) / w > A(".48")
assert (
    3 * A(309).log()
    + 4 * 309
    + alpha * w.log()
    + (alpha - 1) * A(12).log()
    - A("5.76") * w
    < -40 * w.log() - 200
)
assert (alpha + 40) / w < A("5.76")
assert (A("1.45") * 202) ** 4 < budget(202)
for j in range(202, 309):
    lo = A(j)
    hi = lo + 1
    y = A("1.45") * hi / n(lo).sqrt()
    z = A(".68") * y
    damp = (A(".67") - alpha / lo) * (z.sin() / z) / 13
    E0 = 15 * V + 3 * y / lo + A(".001")
    assert (
        A(33) / (n(lo).sqrt() * budget(hi) ** A(".25"))
        + 13 / (n(lo) * lo)
        + 4 / A(27) ** 2
        < damp
    ), (j, damp)
    assert 100**2 * A(-2).exp() + 35 * E0 * 27**3 / n(lo).sqrt() < budget(hi), j
# Finite inversion using four nested Duhamel estimates, rigorous piecewise upper forms.
V = moment(232, 2, 2)
M = moment(232, 10, 8)
M4 = moment(232, 7, 4)
L = n(232)
Q = 200
J = 32
dq = 1 / A(J)
damp = A(".041")
assert budget(232) < 8010
assert A(400) / 2 * (-A(".015") * 400).exp() + 1 / A(".03") < 35
assert h(L) < A(".07")
assert (-A(".057") * h(L) / 2).exp() > A(".998")
assert 240 / L.sqrt() < A("1.39")  # frequency budget including every stencil
angle = A(".68") * 240 / L.sqrt()
assert (A(".67") - alpha / 232) * angle.sin() / angle / 13 > damp
assert ((A("1.39") / 232) ** 2 + 1) ** (alpha / 2) * (
    (A(".68") + alpha / 232) ** 2 + alpha / 232**2
) / 2 < A(".28")

B = A(8010)
# Monotonic upper envelope for cell suprema (last element includes only last cell).
G = []
maximum = 240 * J
for j in range(maximum + 1):
    x = A(j) / J
    G.append(A(1) if j == 0 else A(1).min(B / x**4))
initial = G.copy()
for stage in range(4):
    end = (230 - 10 * stage) * J
    U = A(1)
    R = A(0)
    loss = A(0)
    positive = A(0)
    next_G = []
    for j in range(end + 1):
        x = A(j) / J
        z = x + dq
        # At T in [t-h,t], q' >= .998q. The stencil uses its local left endpoint.
        left = 998 * j // 1000
        g = G[left]
        d2 = 2 * V
        for k in (2, 3, 4, 5, 6, 7, 8, 9):
            val = G[max(0, left - k * J)]
            step = A(k) / 3
            diff = A("6.045") * val / step**2 + A(".0056") * M * step**6
            diff = diff.min(4 * val / k**2 + M4 * k * k / 12)
            d2 = d2.min(diff + V * g)
        E = A("7.5") * d2 / L.sqrt() + 3 * z * g / (232 * L) + A("1e-55")
        c = (-damp * x * dq).exp()
        cap = U + dq * E
        G_j = cap.min(initial[j])
        next_G.append(G_j)
        U = (c * U + dq * E).min(initial[j])
        if stage == 3:
            forcing = E + A(".28") / 11 * z**2 * (-damp * x * x / 2).exp() / L.sqrt()
            rmax = R + dq * forcing
            R = c * R + dq * forcing
            loss += dq * z * z * rmax
            gain = dq * x * x * (-A(".031") * z * z).exp()
            if j < 8 * J:
                assert rmax < (-A(".031") * z * z).exp(), j
            elif j < 20 * J:
                assert positive > dq * z * z * rmax, j
            positive += gain - dq * z * z * rmax
            if j + 1 == 20 * J:
                print("Low-frequency uncertainty through 20", loss.str(9))
            if j + 1 == Q * J:
                print("Full interval uncertainty", loss.str(9))
                print("Cumulative margin at the final frequency", positive.str(9))
                print("Absolute error plus exterior tail", (loss + B / Q).str(9))
                assert loss + B / Q < 80
    for j in range(len(next_G) - 2, -1, -1):
        next_G[j] = next_G[j].max(next_G[j + 1])
    G = next_G
assert 48 * (N(235) + 3) < 2100000
print("Finite right continuation and inversion passed.")
