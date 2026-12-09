"""Certify a polynomial score inequality for every symmetric beta parameter in [1,2]."""

from argparse import ArgumentParser
from math import comb, factorial
from multiprocessing import get_context

from beta_transform_coefficients import coefficients
from flint import arb, arb_mat, ctx

DEGREE = 12
PANELS = 32
NODES = 288
KEPT = 56
BITS = 520
PAIRS = [(i, j) for i in range(2 * DEGREE + 1) for j in range(i + 1)]
BASIS = [(i, j) for i in range(DEGREE + 1) for j in range(i + 1)]


def column(i, j):
    """Index of a monomial moment after exchanging the two copies if necessary."""
    hi, lo = max(i, j), min(i, j)
    return hi * (hi + 1) // 2 + lo


def bernstein_conversion():
    """Convert the first KEPT+1 shifted Chebyshev polynomials to Bernstein form."""
    powers = [[1], [-1, 2]]
    for degree in range(2, KEPT + 1):
        row = [0] * (degree + 1)
        for k, c in enumerate(powers[-1]):
            row[k] -= 2 * c
            row[k + 1] += 4 * c
        for k, c in enumerate(powers[-2]):
            row[k] -= c
        powers.append(row)
    return arb_mat(
        [
            [
                sum(
                    arb(c) * comb(j, k) / comb(KEPT, k)
                    for k, c in enumerate(poly[: j + 1])
                )
                for poly in powers
            ]
            for j in range(KEPT + 1)
        ]
    )


def signed_moments(parameter):
    series = coefficients(parameter, 2 * DEGREE + 1, BITS)
    moments = [c * factorial(k) * 4**k for k, c in enumerate(series)]
    values = []
    for i, j in PAIRS:
        # The unadjusted diagonal coefficient is 2+i+j. Subtract
        # 2/40 before the division by two to certify the uniform margin.
        value = (arb(39) / 20 + i + j) * moments[i] * moments[j]
        if i:
            value -= i * moments[i - 1] * moments[j + 1]
        if j:
            value -= j * moments[i + 1] * moments[j - 1]
        values.append(value / 2)
    return values


def check_positive(matrix):
    """Enclose the successive pivots by symmetric elimination on the lower triangle."""
    size = matrix.nrows()
    smallest = arb.pos_inf()
    for k in range(size):
        pivot = matrix[k, k]
        assert pivot > 0, (k, pivot)
        smallest = min(smallest, pivot.lower())
        for i in range(k + 1, size):
            factor = matrix[i, k] / pivot
            for j in range(i, size):
                matrix[j, i] -= factor * matrix[j, k]
    return smallest


def verify_panels(panels):
    ctx.prec = BITS
    cosines = [(arb(i) / (2 * NODES)).cos_pi() for i in range(4 * NODES)]
    nodes = cosines[1 : 2 * NODES : 2]
    transform = arb_mat(
        [
            [
                (1 if k == 0 else 2) * cosines[(k * (2 * j + 1)) % (4 * NODES)] / NODES
                for j in range(NODES)
            ]
            for k in range(NODES)
        ]
    )
    conversion = bernstein_conversion()
    indices = [
        (column(i + k, j + l), column(i + l, j + k)) for i, j in BASIS for k, l in BASIS
    ]
    # Chebyshev interpolation error on the ellipse of parameter eight.
    errors = [
        arb(32) / 7 * 4 * (1 + i + j) * factorial(i + j) * 100 ** (i + j) / 8**NODES
        for i, j in PAIRS
    ]
    least = arb.pos_inf()
    for panel in panels:
        table = arb_mat(
            [signed_moments(1 + (2 * panel + 1 + y) / (2 * PANELS)) for y in nodes]
        )
        coeffs = transform * table
        controls = conversion * arb_mat(
            [[coeffs[k, j] for j in range(len(PAIRS))] for k in range(KEPT + 1)]
        )
        radii = [
            (error + sum(abs(coeffs[k, j]) for k in range(KEPT + 1, NODES))).upper()
            for j, error in enumerate(errors)
        ]
        for k in range(KEPT + 1):
            values = [controls[k, j] + arb(0, radius) for j, radius in enumerate(radii)]
            gram = arb_mat(
                len(BASIS),
                len(BASIS),
                [(values[h] + values[j]) / 2 for h, j in indices],
            )
            least = min(least, check_positive(gram))
    return least


def main():
    if not __debug__:
        raise SystemExit("Run the verifier with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=4)
    jobs = parser.parse_args().jobs
    if jobs < 1:
        parser.error("--jobs must be positive")
    jobs = min(jobs, PANELS)
    batches = [range(j, PANELS, jobs) for j in range(jobs)]
    with get_context("spawn").Pool(jobs) as pool:
        # Round toward minus infinity before communicating a fixed-width integer.
        bounds = pool.map(pivot_thousandths, batches)
    print("Symmetric beta parameters [1, 2], closed panels:", PANELS)
    print("Polynomial degree in each variable:", DEGREE)
    print("Symmetric basis dimension:", len(BASIS))
    print("Positive definite Bernstein control matrices:", PANELS * (KEPT + 1))
    print("Smallest pivot lower bound, in thousandths:", min(bounds))
    print("Uniform normalized score-test margin: > 1/40")


def pivot_thousandths(panels):
    return int((1000 * verify_panels(panels)).lower().floor().unique_fmpz())


if __name__ == "__main__":
    main()
