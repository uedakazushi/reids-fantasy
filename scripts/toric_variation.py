"""Finite checks for papers/toric-variation.tex, sections 1 and 3 through 5.

Compute mixed areas by convex hulls and compare the lattice formula.
Sum over actual trees independently of the Laplacian determinant.
The local variation and global degeneration arguments are in the paper.
"""
from itertools import combinations, product
from math import gcd, prod

from sympy import Matrix, Symbol, diff, log, pi, simplify, symbols


def det(u, v):
    return u[0]*v[1] - u[1]*v[0]


def sub(u, v):
    return u[0]-v[0], u[1]-v[1]


def hull(points):
    pts = sorted(set(points))

    def side(seq):
        out = []
        for p in seq:
            while len(out) >= 2 and det(sub(out[-1], out[-2]), sub(p, out[-1])) <= 0:
                out.pop()
            out.append(p)
        return out[:-1]

    return side(pts) + side(reversed(pts))


def area2(poly):
    return sum(det(a, b) for a, b in zip(poly, poly[1:]+poly[:1]))


def add(*polys):
    return hull(tuple(map(sum, zip(*points))) for points in product(*polys))


def scale(n, poly):
    return [(n*a, n*b) for a, b in poly]


def edges(poly):
    return [sub(a, b) for a, b in zip(poly, poly[1:]+poly[:1])]


def mixed(a, b):
    twice = area2(add(a, b)) - area2(a) - area2(b)
    assert twice > 0 and twice % 2 == 0
    return twice//2


def lattice(a, b):
    if len(a) == 2:
        v = sub(*a)
        h = [det(v, p) for p in b]
        return max(h)-min(h)
    if len(b) == 2:
        return lattice(b, a)
    # Map the left triangle to the standard one by a unimodular basis.
    o, u, v = a
    u, v = sub(u, o), sub(v, o)
    assert det(u, v) == 1
    x = [det(p, v) for p in b]
    y = [det(u, p) for p in b]
    return max(i+j for i, j in zip(x, y))-min(x)-min(y)


def pairs():
    rays = [(i, j) for i, j in product(range(-2, 3), repeat=2) if gcd(i, j) == 1]
    polys = [hull([(0, 0), v]) for v in rays if v > (0, 0)]
    triangles = set()
    for u, v in combinations(rays, 2):
        if abs(det(u, v)) == 1:
            p = hull([(0, 0), u, v])
            triangles.add(tuple(sub(x, p[0]) for x in p))
    polys.extend(list(p) for p in sorted(triangles))
    checked = 0
    for a, b in combinations(polys, 2):
        if set(edges(a)) & set(edges(b)):
            continue
        d = mixed(a, b)
        assert d == lattice(a, b)
        assert d >= 2 or len(a) == len(b) == 2
        assert all(gcd(*v) == 1 for v in edges(add(a, b)))
        checked += 1
    return checked


def trees(weights, n):
    total = 0
    for candidate in combinations(weights, n-1):
        seen = {0}
        for _ in range(n-1):
            for e in candidate:
                if seen.intersection(e):
                    seen.update(e)
        if len(seen) == n:
            total += prod(weights[e] for e in candidate)
    return total


def check(poly, n_ij):
    n = len(poly)
    t = list(range(1, n+1))
    d = {(i, j): mixed(poly[i], poly[j]) for i, j in combinations(range(n), 2)}
    lhs = area2(add(*(scale(i, p) for i, p in zip(t, poly))))
    rhs = sum(i*i*area2(p) for i, p in zip(t, poly))
    assert lhs == rhs + 2*sum(w*t[i]*t[j] for (i, j), w in d.items())
    weights = {(i, j): w*n_ij(i, j) for (i, j), w in d.items()}
    lap = Matrix.zeros(n)
    for (i, j), w in weights.items():
        v = Matrix.eye(n)[:, i] - Matrix.eye(n)[:, j]
        lap += w*v*v.T
    assert lap.rank() == n-1
    index = lap[:-1, :-1].det()
    assert index == trees(weights, n)
    width = (Matrix(t).T*lap*Matrix(t))[0, 0]
    assert width >= n*n*(n*n-1)//12
    return index, width


def examples():
    def seg(x, y):
        return [(0, 0), (x, y)]
    tri = [(0, 0), (1, 0), (0, 1)]
    right = [(0, 0), (1, 0), (1, 1)]
    flip = scale(-1, right)
    basis = [seg(1, 0), seg(0, 1)]
    hexagon = basis+[seg(1, 1)]
    assert edges(add(*hexagon)) == edges(add(right, flip))

    def once(i, j):
        return 1

    for k in range(1, 101):
        assert check([basis[0], seg(1, k)], once) == (k, k)
    assert check([tri, seg(1, 2)], once) == (3, 3)
    assert check([right, flip], once) == (2, 2)
    assert check(hexagon, once) == (3, 6)
    directions = hexagon+[seg(1, 2), seg(2, 1), seg(1, -1)]
    # Contact orders for p_i=t^{i+1} or p_i=(i mod 2)t + t^{i+2}.
    for r in range(2, 7):
        for orders in (once, lambda i, j: i+1,
                       lambda i, j: i+2 if i % 2 == j % 2 else 1):
            check(directions[:r], orders)


def log_term():
    radius = Symbol("r", positive=True)
    model = pi/2*radius**2*log(radius)
    delta = 2*(diff(model, radius, 2)+diff(model, radius)/radius)
    assert simplify(delta-4*pi*log(radius)) == 4*pi
    assert 8*(2*pi)**2*pi/2 == (2*pi)**4/pi


def degree_five():
    plane = Matrix.eye(5)
    prod_form = Matrix.diag(1, -1, -1, -1, -1)
    exceptional = plane[:, 1:]
    h = 3*plane[:, 0]-exceptional*Matrix.ones(4, 1)
    pencils = Matrix.hstack(*(plane[:, 0]-plane[:, i] for i in range(1, 5)),
                            h-plane[:, 0])
    assert pencils*Matrix.ones(5, 1) == 2*h
    assert pencils.T*prod_form*pencils == Matrix.ones(5)-plane
    roots = Matrix.vstack(Matrix.eye(4), -Matrix.ones(1, 4))
    gram = roots.T*roots
    realized = pencils*roots
    assert realized.T*prod_form*h == Matrix.zeros(4, 1)
    assert -realized.T*prod_form*realized == gram and gram.det() == 5
    # The restrictions of the five coordinate functionals to the root lattice.
    assert roots*gram.inv()*roots.T == plane-Matrix.ones(5)/5
    n = symbols('n1:6')
    variation = roots.T*Matrix.diag(*n)*roots
    assert (variation.det()-sum(prod(n[:i]+n[i+1:]) for i in range(5))).expand() == 0
    assert variation.subs(dict.fromkeys(n, 1)) == gram
    assert variation[0, 1] == n[4]
    assert all(variation[i, i]-variation[0, 1] == n[i] for i in range(4))
    # Each coordinate of a vector of squared norm at most 8 has absolute value <= 2.
    nonzero = (-2, -1, 1, 2)
    norm = lambda m: sum(x*x for x in m)
    assert min(norm(m) for m in product(nonzero, repeat=5) if sum(m) == 0) == 8


if __name__ == '__main__':
    degree_five()
    log_term()
    examples()
    print(f"OK: {pairs()} mixed area pairs; trees through 6 vertices; integral constant; A4 lattice, determinant and minimum")
