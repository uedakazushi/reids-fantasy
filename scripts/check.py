"""Exact checks for the incidence calculation, width, and rank-four formulas."""
from fractions import Fraction as Fr
from itertools import combinations_with_replacement, product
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

# Products of the half-turn monodromies, in the order 1,3,2,4.
J = s.diag(*([s.Matrix([[0, 1], [-1, 0]])] * 2))
def half_turn(v, d, m):
    v, d = s.Matrix(v), s.Matrix(d)
    assert (v.T * J * d)[0] == 1
    projection = (d*v.T - v*d.T)*J
    M = s.eye(4) - 2*projection + m*v*v.T*J
    assert M.T*J*M == J
    return M

e = s.eye(4)
cases = [(13, e[:,0], e[:,1]),
         (1099, [1,0,0,2], [0,3,1,1]),
         (16, e[:,2], e[:,3]),
         (4, [1,0,0,1], [0,2,1,0])]
mats = [half_turn(v, d, m) for m,v,d in cases]
assert (mats[0]*mats[1]*mats[2]*mats[3]-e).applyfunc(lambda x: x % 8) == s.zeros(4)
print("Four half-turns: local product identity modulo 8 for fourth width 8")

# Cusp areas in the proof of Corollary 6.17 and Proposition 6.18.
pi_upper = Fr(22, 7)
r = Fr(103, 10)
assert r**3 < 1099 and r-1/r+3*(r-1)/(r+1) > 4*pi_upper
for areas, bounds in [
    ([260,153,1290,135,85], [52,16,8,2]),
    ([260,153,1290,110,110], [52,16,4,4])
]:
    L = [Fr(x,100) for x in areas]
    assert sum(L) > 6*pi_upper
    for i, a, w in [(0,Fr(296,100),13), (2,Fr(13),1099)]:
        assert a**3 < 2*w and a-1/a > L[i]
    for j, b in zip([0,1,3,4], bounds):
        assert (L[2]*L[j]+2)**3 < 1099*b
    for i,j in combinations_with_replacement([0,1,3,4], 2):
        if (i,j) != (0,0):
            assert L[i]*L[j] <= 4
print("Cusp areas and all pairwise inequalities OK")

# The mod-four character used after the mod-two reduction to S_3.
def mul4(x, y):
    a,b,c,d = x
    e,f,g,h = y
    return tuple(t % 4 for t in (a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h))

T, U = (1,1,0,1), (1,0,3,1)
todo = [(1,0,0,1)]
chi = {todo[0]: 0}
while todo:
    x = todo.pop()
    for y in (T, U):
        z = mul4(x, y)
        v = (chi[x] + 1) % 4
        if z not in chi:
            todo.append(z)
            chi[z] = v
        assert chi[z] == v
assert len(chi) == 48 and chi[(3,0,0,3)] == 2
for a,b in product(range(4), repeat=2):
    if a%2 or b%2:
        assert chi[((1-a*b)%4, a*a%4, -b*b%4, (1+a*b)%4)] == 1
print("SL(2,Z/4) character and all primitive directions OK")

# Local discriminants in §7. The identities do not test the analytic limits.
X, S, r, h, delta, U, B, C, t, w = s.symbols("X S r h delta U B C t w")
def invariants(poly):
    poly = s.Poly(poly, X)
    a,b,c = (poly.nth(i) for i in (2,1,0))
    return s.expand(a**2+12*c), s.expand(72*a*c-27*b**2-2*a**3)
P4 = (X**2-U)**2 + t*(B*X+C)
I,J = invariants(P4)
disc = s.discriminant(P4, X)
assert s.expand(27*disc-4*I**3+J**2) == 0
assert s.expand(disc.coeff(t,2)-256*U**2*(C**2-U*B**2)) == 0
I,J = invariants((X+S)**2*((X-S)**2-r))
assert s.expand(I-(4*S**2-r)**2) == s.expand(J+2*(4*S**2-r)**3) == 0
Y = X+S
P4 = (Y**2-2*(S+delta)*Y-h)**2 + 4*delta*Y**3
assert s.expand(P4).coeff(X) == 16*delta*S**2+8*delta**2*S+4*delta*h
for g in (X*(X-w**2), X**2-w**3, X*(X-w)*(X+w)):
    for n in (2,3,4):
        D = s.Poly(s.discriminant(g**n-t,X), t)
        lc = D.nth(min(i for i, in D.monoms()))
        ratio = s.cancel(lc/s.discriminant(g,X)**n)
        assert ratio.is_Rational and ratio != 0
# A two-stage splitting with n0=4, n1=2, m1=1, m2=2.
g = X*(X-w**2)
D = s.Poly(s.discriminant(((g-t)**2-t**4)*((g+t)**2-t**4),X), t)
lc = D.nth(min(i for i, in D.monoms()))
ratio = s.cancel(lc/s.discriminant(g,X)**4)
assert ratio.is_Rational and ratio != 0
print("Local quartic identities and ten discriminant examples OK")
