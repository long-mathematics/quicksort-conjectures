"""Interval moment test for the binary beta-split limits in notes/beta-shape.md."""

from math import comb

from flint import arb as A
from flint import arb_series as S
from flint import ctx


def moments(alpha, order):
    """Return E[(mu X)^k]/k! using the beta integral and centered recursion."""
    ctx.prec = 512
    ctx.cap = order + 1
    a = A(alpha)
    mu = (2 * a + 1).digamma() - (a + 1).digamma()
    B = [(S([a + i, 1]).lgamma() - a.lgamma()).exp() for i in range(order + 1)]
    D = S([0, -mu]).exp()
    m = [A(1), A(0)]
    for n in range(2, order + 1):
        C = ((2 * a).lgamma() - S([2 * a + n, 1]).lgamma()).exp()
        # Temporarily set the unknown m[n] to zero on both sides.
        P = [b * S(m) for b in B[: n + 1]]
        value = -sum(m[k] * D[n - k] for k in range(n))
        for i in range(n + 1):
            j = n - i
            value += sum(
                P[i][i - r] * P[j][j - s] * C[r + s] * comb(r + s, r)
                for r in range(i + 1)
                for s in range(j + 1)
            )
        gap = 1 - 2 * B[n][0] * C[0]
        assert gap > 0
        m.append(value / gap)
    return m


def main():
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    alpha = 35
    m = moments(alpha, 7)
    v = S([x * (4 * alpha) ** k for k, x in enumerate(m)]) * S([0, 2]).exp()
    print(f"Beta({alpha}, {alpha}), normalized moments of 4 alpha mu X + 2")
    for j in (5, 6, 7):
        assert v[j] > 0
        print(f"m_{j} =", v[j].str(18))
    ratio = v[5] * v[7] / v[6] ** 2
    assert A("1.00020240552") < ratio < A("1.00020240554")
    print("m_5 m_7 / m_6^2 =", ratio.str(18))
    print("Log-concavity inequality violated.")


if __name__ == "__main__":
    main()
