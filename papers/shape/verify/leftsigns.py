"""Uniform left-tail derivative sign margins, orders one through eight."""

from central import interpolate
from flint import arb as A
from math import comb

assert interpolate(0)[-1].lower() - A(8) / 64 > A("-2.5")
z = A("6.72")


def g(j, c):
    # integral from 0 to infinity of q^(2j) exp(-c q^2)
    v = (A.pi() / c).sqrt() / 2
    for i in range(j):
        v *= (2 * i + 1) / (2 * c)
    return v


def weighted(j, c):
    return sum(comb(4, i) * g(i + j, A(c)) / 64**i for i in range(5))


c = A(".282")
assert g(0, c) - (-c * z * z).exp() / (2 * c * z) > A("1.6")
a = A(".062").sqrt()
b = A(".1") / 8 + A(8) / (3 * 512)
assert (
    a * a * weighted(1, ".231")
    + 2 * a * b * weighted(2, ".231")
    + b * b * weighted(3, ".231")
) / 2 < A(".53")
assert 2 * (weighted(0, ".230995") - weighted(0, ".231")) < A(".001")
d = 19 + A(42) / 64
assert ((1 + z * z / 64) / (1 + z * z / d)) ** 4 * d / z < A(".22")
print("Left sign bounds passed.")
