"""Certify four rightmost-root thresholds of multipivot leaf counts."""

from fractions import Fraction
from math import factorial, lcm


def verify(real_part, height, first_arity):
    scale = lcm(real_part.denominator, height.denominator)
    x = int(scale * real_part)
    y = int(scale * height)
    real, imaginary = 1, 0
    half_turns = 0
    previous_sign = 1
    for arity in range(1, first_arity + 1):
        factor_real = x + (arity - 1) * scale
        real, imaginary = real * factor_real - imaginary * y, real * y + imaginary * factor_real
        assert imaginary != 0
        sign = 1 if imaginary > 0 else -1
        half_turns += int(sign != previous_sign)
        previous_sign = sign
        modulus_squared = real**2 + imaginary**2
        target_squared = (scale**arity * factorial(arity + 1)) ** 2
        if arity < first_arity:
            assert modulus_squared > target_squared and half_turns < 2
        else:
            assert modulus_squared < target_squared and half_turns == 2

    # This difference increases with K, since x/scale < 2.
    assert x < 2 * scale
    assert (x + first_arity * scale) ** 2 + y**2 < ((first_arity + 2) * scale) ** 2
    print(f"Re(s) > {real_part}: first pivot count {first_arity}; test height {height}")


if __name__ == "__main__":
    for real_part, height, first_arity in [
        (0, Fraction(16, 5), 7),
        (1, Fraction(11, 4), 13),
        (Fraction(3, 2), Fraction(441, 200), 26),
        (Fraction(7, 4), Fraction(1741, 1000), 57),
    ]:
        verify(Fraction(real_part), height, first_arity)
