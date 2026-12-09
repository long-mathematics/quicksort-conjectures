"""Local symbolic and finite checks for the thinning proof in sections 1–2."""
from itertools import product
import sympy as sp
v,w=sp.symbols("v w",positive=True)
# Express pivot and uniform target in terms of retained length and rescaled target.
for pivot,target in [(v,v*w),(1-v,1-v+v*w)]:
    jac=sp.Matrix([pivot,target]).jacobian([v,w]).det()
    assert sp.simplify(abs(jac)-v)==0
    assert sp.integrate(abs(jac),(v,0,1),(w,0,1)) == sp.Rational(1,2)
for length in range(1,13):
    words=set(product((0,1),repeat=length))
    marked={(b[0],*(x^y for x,y in zip(b,b[1:]))) for b in words}
    assert marked==words
print("PASS: both Jacobians, fair side probabilities, XOR marking through 12 bits")
