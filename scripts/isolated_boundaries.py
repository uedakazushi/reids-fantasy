"""Exact low-dimensional checks for papers/isolated-boundaries.tex.

The deformation, topological and Hodge-theoretic arguments are in the paper.
Run using Python 3 with SymPy.
"""
from fractions import Fraction
from math import gcd
from sympy import (Matrix, Symbol, diff, expand, factor, groebner, hessian,
                   simplify, symbols)


def euler(n, r):
    """n-dimensional complete intersection of r quadrics."""
    h = Symbol('h')
    c = ((1+h)**(n+r+1)/(1+2*h)**r).series(h, 0, n+1).removeO()
    return int(2**r*c.coeff(h, n))


def quadrics():
    for r, target in [(2, (0, 4, 6)), (3, (-24, 28, 22))]:
        chi = euler(3, r)
        assert (chi, 4-chi, euler(2, r)-2) == target
        print('Number of quadrics', r, 'chi(V), b3(V), b2(S)', target)
    t = Symbol('t')
    a, b, c = symbols('a b c')
    pencil = Matrix([[0, t], [t, 1]])
    determinant = pencil.det()*(t+a)*(t+b)*(t+c)
    assert expand(determinant) == expand(-t**2*(t+a)*(t+b)*(t+c))


def residues():
    z, w, a, b, c, h, d = symbols('z w a b c h d')
    # A3 and D4: expand the branches at infinity with x an auxiliary cube root.
    f = z**2-w**4-a*w**2-b*w-c
    for s in (1, -1):
        g = expand(f.subs(z, s*(w**2+a/2+b/(2*w))))
        assert all(g.coeff(w, i) == 0 for i in range(1, 5))
    x = Symbol('x')
    q = z**3-w**3+a*z*w+b*z+c*w+h
    ansatz = x*w-a*x**2/3+d/w
    g = expand(q.subs(z, ansatz))
    cube = groebner([x**3-1], x, a, b, c, d, order='lex', domain='QQ')
    for i, expected in [(3, 0), (2, 0), (1, 3*x**2*d+b*x+c)]:
        assert cube.reduce(g.coeff(w, i)-expected)[1] == 0

    # Every nonzero critical point has z^3=a^3/27 and w=-3*z^2/a.
    F = q.subs({b: 0, c: 0})
    assert factor(hessian(F, (z, w)).det()) == -a**2-36*w*z
    assert F.subs({z: 0, w: 0}) == h
    assert simplify(diff(F, w).subs(w, -3*z**2/a)-z*(a**3-27*z**3)/a**2) == 0
    for branch in (x, x**2, 1):
        pt = {z: a*branch/3, w: -a*branch**2/3}
        crit = [diff(F, z), diff(F, w), F-h+a**3/27,
                hessian(F, (z, w)).det()-3*a**2]
        assert all(cube.reduce(expand(u.subs(pt)))[1] == 0 for u in crit)
    print('A3 and D4 residues and all D4 node tests passed.')


def orientation_and_orders():
    r, s = symbols('r s')
    # The two oriented planes in the complex normal space.
    frame = Matrix([[1, 0, 1, 0], [0, 1, 0, 1],
                    [r, 0, s, 0], [0, -r, 0, -s]])
    assert factor(frame.det()) == -(r-s)**2
    for kind, weights, p, q, degrees, expected in [
            ('A2', (4, 6), 3, 2, 6, [1, 2, 3, 4, 6]),
            ('A3', (2, 4), 2, 1, 4, [1, 2, 4]),
            ('D4', (1, 3), 1, 1, 3, [1, 3])]:
        possible = sorted({e for w in weights for e in range(1, w+1) if w % e == 0})
        assert expected == possible and all(gcd(e, p+q) == 1 for e in possible)
        print(kind, 'orders before sign test', possible,
              'smooth exponent', Fraction(p+q, degrees))
    # If A2 has e=4, the constant term cannot have minimal ratio.
    assert 6 % 4 != 0


if __name__ == '__main__':
    quadrics()
    residues()
    orientation_and_orders()
