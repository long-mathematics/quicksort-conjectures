"""Exact identity check for the averaged 1/x coefficient in notes/right-tail.md.

We clear denominators by w^3 (1-1/w). The expressions then have degree
at most 4 in w and are affine separately in log(2), Euler's constant,
lambda and k. A Cartesian interpolation grid proves the rational identity.
This verifies algebra only, not uniform analytic error estimates.
"""
from fractions import Fraction as Q
from itertools import product


def check(w, log2, gamma, lam, k):
    # Write v=z-x=v0+v1/x+..., R mean-one exponential, E Y=0,
    # E R=1, E R^2=2 and E R log R=1-gamma. No sampling.
    D = 1 - 1 / w
    beta = 2 * log2 + 2 * gamma - Q(1, 2)
    expected_v0 = -1 + 1 / w
    expected_v0_sq = 1 - 2 / w + 2 / w**2
    expected_v1 = (2 * w + 1 + 2 * log2 - 2 * (1 - gamma) + 2 / w) / w

    # Logarithmic slope = -w + slope1/x, curvature = curvature1/x.
    # Include k log w in the exponent, and the full (1-u)^(-1-k) Jacobian.
    slope1 = (-2 * w - beta + (k - Q(1, 2)) / w - lam / w**2) / D
    curvature1 = -1 / D
    jacobian1 = (k + 1) / w
    coefficient = (jacobian1 - w * expected_v1 + slope1 * expected_v0
                   + curvature1 * expected_v0_sq / 2)
    target = (lam - 1 / (2 * D)) / w**2
    if coefficient != target:
        raise ArithmeticError((w, log2, gamma, lam, k, coefficient, target))


if __name__ == "__main__":
    points = 0
    for args in product(range(2, 7), (0, 1), (0, 1), (-1, 0, 1), (0, 1, 5)):
        check(*map(Q, args))
        points += 1
    print(f"Kernel coefficient identity verified at {points} rational grid points.")
