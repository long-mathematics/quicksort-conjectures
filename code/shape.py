"""Nonrigorous Fourier check for the limiting density and its first two derivatives.

Requires NumPy and SciPy. No randomness. Use OPENBLAS_NUM_THREADS=1 for speed.
"""
import numpy as np
from scipy.special import roots_legendre
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq


def iterate(step, cutoff, order, rounds):
    t = np.linspace(0, cutoff, round(cutoff/step)+1)
    z, weights = roots_legendre(order)
    v = (z+1)/2
    u = v**4/2
    w = weights * 2*v**3
    w /= w.sum()
    g = 1 + 2*u*np.log(u) + 2*(1-u)*np.log1p(-u)
    g -= g@w  # enforce exact centering up to roundoff
    phase = np.exp(1j*np.outer(t,g))*w
    a, b = np.outer(t,u), np.outer(t,1-u)
    phi = np.exp(-0.5*(7-2*np.pi**2/3)*t**2)
    for _ in range(rounds):
        spl = CubicSpline(t,phi,bc_type=((1,0.),(1,0.)))
        phi = (phase*spl(a)*spl(b)).sum(axis=1)
        phi[0] = 1
    return t, phi


def check(step, cutoff, order, rounds):
    t, phi = iterate(step,cutoff,order,rounds)
    W = np.ones(len(t))
    W[1:-1:2], W[2:-1:2] = 4,2
    mat = np.array([phi*W*(-1j*t)**k for k in range(3)]).T * (step/(3*np.pi))

    def density(x):
        return (np.exp(-1j*t*x) @ mat).real

    x = np.linspace(-1.7,5,671)
    f, df, ddf = np.array([density(xi) for xi in x]).T
    crossings = np.flatnonzero(np.diff(np.sign(df)))
    mode = brentq(lambda xx:density(xx)[1], -0.5, 0.)
    print(f'step {step}, cutoff {cutoff}, nodes {order}, iterations {rounds}')
    print(f'mode {mode:.8f}, peak {density(mode)[0]:.8f}, derivative sign changes {len(crossings)}')
    print(f'min f on grid {min(f):.7g}, max log-density curvature {max(ddf/f-(df/f)**2):.7g}')
    print(f'phi(1) {phi[round(1/step)]:.10f}')
    return phi[round(1/step)]


def finite(N):
    # Complex probability generating recursion evaluated at exp(i/N).
    # Phi here is for centered comparisons divided by n+1, evaluated at 1.
    a = np.ones(N,complex)
    for n in range(2,N):
        a[n] = np.exp(1j*(n-1)/N)*np.dot(a[:n],a[n-1::-1])/n
    mu = 2*N*sum(1/j for j in range(1,N))-4*(N-1)
    return a[-1]*np.exp(-1j*mu/N)


if __name__ == '__main__':
    print('Floating-point diagnostics only. The spatial grid has 671 points on [-1.7,5].')
    check(0.025,40,72,48)
    phi1 = check(0.0125,48,112,56)
    print('N, [phi_N(1) - phi(1)] N/log N, predicted limit phi(1)')
    for N in (64,256,1024,4096,16384):
        print(f'{N:5}  {(finite(N)-phi1)*N/np.log(N):.7f}  {phi1:.7f}')
