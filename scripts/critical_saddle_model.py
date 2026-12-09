"""Analytic approximation to the tilted entropy log transform on the critical bracket."""

from flint import arb as A
from flint import arb_poly as P

COEFFICIENTS = (
    "8.03727275007773412e-03",
    "-1.38983712609010070e-02",
    "9.12585737851522895e-03",
    "-4.67340990979006696e-03",
    "1.91236757975184885e-03",
    "-6.36362814599846687e-04",
    "1.73914160588692113e-04",
    "-3.91285823329297228e-05",
    "7.22561144249014632e-06",
    "-1.09979414018589341e-06",
    "1.47631453299556837e-07",
    "-2.23579119731025639e-08",
    "4.60120711784800575e-09",
    "-9.13468666783455993e-10",
    "8.92058558036503999e-11",
    "1.75889085849827339e-11",
    "-5.58215354378078362e-12",
    "-3.64229962260958467e-12",
    "4.11073363934179990e-12",
    "-2.58455932879574973e-12",
    "1.23657281309110502e-12",
    "-4.97494647202760917e-13",
)


class Candidate:
    def __init__(self, a):
        coef = COEFFICIENTS
        self.a = a
        self.d = ((2 * a + 1).digamma() - (a + 1).digamma()) / a
        self.p = (((2 * a + 1).lgamma() - (a + 1).lgamma()) / a).exp()
        self.b = -self.p.log() + (a + 1).digamma() - 1 + (a + 1) * self.d / 2
        self.c = (3 * a - 1) / 2
        p0 = P([1])
        p1 = P([0, 1])
        h = A(coef[0]) * p0 + A(coef[1]) * p1
        for v in coef[2:]:
            p0, p1 = p1, 2 * P([0, 1]) * p1 - p0
            h += p1 * A(v)
        self.h = h
        self.H = h.integral() * (A(171) / 2)
        self.dh = h.derivative() * (A(2) / 171)
        self.ddh = self.dh.derivative() * (A(2) / 171)

    def J(self, z):
        return (
            self.p * (self.d * z).ei()
            - self.d * z * z / 2
            + self.b * z
            - self.c * z.log()
            + self.H((2 * z - 317) / 171)
        )

    def deriv(self, z):
        return (
            self.p * (self.d * z).exp() / z
            - self.d * z
            + self.b
            - self.c / z
            + self.h((2 * z - 317) / 171)
        )

    def second(self, z):
        return (
            self.p * (self.d * z).exp() / z * (self.d - 1 / z)
            - self.d
            + self.c / z**2
            + self.dh((2 * z - 317) / 171)
        )

    def third(self, z):
        return (
            self.p * (self.d * z).exp() / z * ((self.d - 1 / z) ** 2 + 1 / z**2)
            - 2 * self.c / z**3
            + self.ddh((2 * z - 317) / 171)
        )
