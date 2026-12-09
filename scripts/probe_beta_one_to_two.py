"""Numerical curvature probe for symmetric beta splits. Requires NumPy and SciPy."""

from multiprocessing import get_context

import numpy as np
from scipy.special import roots_jacobi


def scan(parameter, nodes, step, cutoff):
    u, weights = roots_jacobi(nodes, parameter - 1, parameter - 1)
    u = (1 + u) / 2
    v = 1 - u
    weights /= weights.sum()
    entropy = -u * np.log(u) - v * np.log(v)
    toll = 4 * (weights @ entropy - entropy)
    variance = weights @ toll**2 / (1 - weights @ (u**2 + v**2))
    frequencies = np.arange(round(cutoff / step) + 1) * step
    multiplier = weights * np.exp(1j * frequencies[:, None] * toll)

    # Interpolation at the smaller and larger child uses the same weights
    # in reverse column order, by symmetry of Gauss-Jacobi quadrature.
    arguments = frequencies[:, None] * u / step
    left = np.minimum(np.floor(arguments).astype(int), len(frequencies) - 4)
    offsets = np.arange(-2, 4)
    indices = left[:, :, None] + offsets + 2
    basis = np.ones(indices.shape)
    for j, k in enumerate(offsets):
        for other in offsets:
            if k != other:
                basis[:, :, j] *= (arguments - left - other) / (k - other)

    phi = np.exp(-variance * frequencies**2 / 2).astype(complex)
    for _ in range(125):
        extended = np.r_[phi[2:0:-1].conj(), phi]
        child = np.sum(extended[indices] * basis, axis=2)
        updated = np.sum(multiplier * child * child[:, ::-1], axis=1)
        updated[0] = 1
        # Remove the translation drift using an odd finite difference at zero.
        mean = (45 * updated[1].imag - 9 * updated[2].imag + updated[3].imag) / (
            30 * step
        )
        updated *= np.exp(-1j * mean * frequencies)
        change = np.max(abs(updated - phi))
        phi = updated
        if change < 3e-13:
            break
    else:
        raise ArithmeticError("Split iteration did not converge at this resolution")

    positions = np.linspace(-1.5, 3.5, 201)
    integrand = np.exp(-1j * positions[:, None] * frequencies) * phi
    density, first, second = [
        np.trapezoid(((-1j * frequencies) ** k * integrand).real, dx=step, axis=1)
        / np.pi
        for k in range(3)
    ]
    if np.min(density) <= 0:
        raise ArithmeticError("Nonpositive numerical density")
    return float(np.max(second / density - (first / density) ** 2))


if __name__ == "__main__":
    with get_context("spawn").Pool(4) as pool:
        for nodes, step, cutoff in [(96, 0.08, 45), (160, 0.05, 55)]:
            grid = np.linspace(1, 2, 17)
            maxima = pool.starmap(scan, [(a, nodes, step, cutoff) for a in grid])
            print(f"{nodes} split nodes, frequency step {step}, cutoff {cutoff}")
            print("Largest sampled log curvature:", max(maxima))
            print("At parameters 1, 3/2 and 2:", *(maxima[i] for i in (0, 8, 16)))
