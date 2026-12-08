"""Exploratory Fourier inversion for derivatives 1 to 8. No error enclosure."""
import numpy as np
from shape import iterate


def experiment(step, nodes):
    t, phi = iterate(step, 65, nodes, 55)
    # Trapezoidal rule on the positive half of the Fourier integral.
    phi[[0, -1]] *= 0.5
    kernels = np.column_stack([phi*(-1j*t)**k for k in range(1, 9)])
    x = np.arange(-200, 401)/100
    values = np.vstack([(np.exp(-1j*np.outer(part, t)) @ kernels).real
                        for part in np.array_split(x, 12)]) * (step/np.pi)
    print(f"step {step}, nodes {nodes}, cutoff 65, iterations 55")
    counts = []
    for v in values.T:
        signs = np.sign(v[v != 0])
        counts.append(np.count_nonzero(np.diff(signs)))
    print("Sampled sign changes on [-2, 4] at step 0.01, orders 1 to 8:", *counts)
    print("x and estimated eighth derivative")
    for i in [-200, -170, -140, -109, -75, -30, 20, 56, 90, 150, 350]:
        print(f"{i/100:5.2f} {values[i+200, -1]: .6g}")


if __name__ == "__main__":
    for configuration in [(0.0125, 96), (0.00625, 150)]:
        experiment(*configuration)
