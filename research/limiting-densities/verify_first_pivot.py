"""Exact checks for the first-pivot mixture, including its conditional means."""
import sympy as sp
u = sp.symbols('u', positive=True)
m, e = 6*u*(1-u), 3*(u**2+(1-u)**2)/2
assert sp.expand(m/3 + 2*e/3) == 1
# Both pivot densities are symmetric, so the two logarithmic integrals are equal.
for density, mean in [(m, -sp.Rational(1,6)), (e, sp.Rational(1,12))]:
    assert sp.integrate(density, (u,0,1)) == 1
    assert 1+4*sp.integrate(sp.expand(density*u)*sp.log(u), (u,0,1)) == mean
print("PASS: normalized pivot densities, mixture and component means")
