"""Exact checks for the incidence calculation, width, and rank-four formulas."""
from itertools import product
import sympy as s

u, v, d, p, q, a, b, c = s.symbols("u v d p q a b c")
polynomial = u*v*(u+v+d)+b*u+c*v+a
marked = {b: -v*(2*u+v+d), c: -u*(2*v+u+d), a: u*v*(2*u+2*v+d)}
for term in (polynomial, polynomial.diff(u), polynomial.diff(v)):
    assert s.expand(term.subs(marked)) == 0
quad = -p*marked[b]-q*marked[c]
assert s.factor(s.hessian(quad, (u, v, d)).det()) == 2*p*q*(p+q)
det = s.hessian(polynomial, (u, v)).det()
for x, y in [(0, 0), (-d, 0), (0, -d)]:
    assert s.expand(det.subs({u: x, v: y})+d**2) == 0
den = p*v+q*u
quartic = s.cancel(den**2 * det.subs(d, -quad.subs(d, 0)/den))
assert s.expand(quartic - (4*p**2*u*v**3-p**2*v**4+6*p*q*u**2*v**2
                            -q**2*u**4+4*q**2*u**3*v)) == 0
poly = quartic.subs(v, 1)
assert s.factor(s.discriminant(poly,u)) == -6912*p**4*q**4*(p+q)**4
assert s.factor(poly.subs(u,-p/q)) == -p**2*(p+q)**2/q**2
print('Marked discriminant and ruling cover OK')
for degrees, width in [((1, 1), 2), ((1, 2), 5)]:
    m = s.Matrix(degrees[::-1])
    m[1] *= -1
    assert m.dot(degrees) == 0 and m.dot(m) == width and s.gcd(*m) == 1
z = s.symbols('z')
last = s.Function('g')(z)+c*z*s.log(z)
fprime = last-z*last.diff(z)
assert s.simplify(fprime.diff(z,2)+z*last.diff(z,3)+last.diff(z,2)) == 0
assert s.simplify(fprime.diff(z)*last.diff(z,3)-last.diff(z,2)*fprime.diff(z,2)
                  -last.diff(z,2)**2) == 0
print('Widths, Yukawa coupling, and Wronskian OK')
odd = {(a,b,c,d) for a,b,c,d in product(range(2), repeat=4) if (a*b+c*d)%2}
moved = [(a,b,c,d) for a,b,c,d in odd if (a,b^(a^1),c,d)!=(a,b,c,d)]
assert len(odd)==6 and len(moved)==2
print("Odd quadratic refinements OK")
