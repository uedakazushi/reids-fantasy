"""Exact polynomial elimination in the degree-four triple-contact proof."""
import sympy as sp

x, u, a, b, g, r0, r1, lam = sp.symbols("x u a b g r0 r1 lam")
v = b + a*(u-a)  # residue on the third sheet
s = 1 + u*x + v*x**2 + g*x**3
q = 1 + a*x + b*x**2 - g**2*x**3
r = r0 + r1*x + (v*g**2-b*g)*x**2 + g**3*x**3
H = lam*x**3 - q**2/4 - r*s

# Only degrees 0..9 are needed; s is a unit at x=0.
def product(*factors):
    p = sp.Poly(1, x)
    for z in factors:
        p = (p*sp.Poly(z, x)).rem(sp.Poly(x**10, x))
    return p.as_expr()


coeff = [1]
for j in range(1, 7):
    coeff.append(sp.expand(-sum(coeff[j-i]*s.coeff(x,i)
                                for i in range(1, min(j,3)+1))))
w = sum(c*x**i for i,c in enumerate(coeff))
assert product(x**3, s, w) == x**3
jet = (H + product(x**3, r,q,w)/2
       + product(x**6, r,q,q,w,w,w)/4 - product(x**6, r,r,w,w)/4
       + product(x**9, r,q,q,q,w,w,w,w,w)/4 - product(x**9, r,r,q,w,w,w,w)/2)
equations = [sp.expand(jet).coeff(x,i) for i in range(10)]
# Solve degrees 0, 1, 3 successively by a linear equation with constant pivot.
sub = {}
for i, z in ((0,r0), (1,r1), (3,lam)):
    poly = sp.Poly(equations[i].subs(sub), z)
    assert poly.degree() == 1 and poly.LC() in {1,-1}
    sub[z] = sp.expand(-poly.nth(0)/poly.LC())

G = sp.groebner([p.subs(sub) for p in equations], u,b,a,g, domain=sp.QQ, order="grevlex")
print(G)
assert G.reduce(sub[lam])[1] == 0
print("Triple contact k=4, p=1: lambda belongs to the coefficient ideal over Q.")
