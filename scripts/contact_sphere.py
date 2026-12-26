"""Exact lattice checks for algebraic-dimension, §11 (Python 3 and SymPy)."""
from itertools import combinations
from math import gcd

from sympy import Matrix, eye, zeros, ZZ, symbols
from sympy.matrices.normalforms import smith_normal_form


def invariant_factors(matrix):
    form = smith_normal_form(matrix, domain=ZZ)
    return tuple(abs(c) for c in form.diagonal())


def verify_identities():
    """Polynomial identities for the two-integer family, before choosing a lattice."""
    m, k = symbols("m k")
    e, a, b, v = eye(4).columnspace()
    form = v*e.T - e*v.T + a*b.T - b*a.T
    targets = [a, -a + m*b, a + k*b]
    weights = [-(m+k), m**2+(m-1)*k, m]
    trace = 2 - m**2 - k**2 - (m+k)**2 + m*k*(m+k)
    product = eye(4)
    relation = zeros(4, 1)
    for u, c in zip(targets, weights):
        relation += c * product * u
        product *= eye(4) + u*u.T*form
    assert relation.expand() == zeros(4, 1)
    assert (product.trace()-2-trace).expand() == 0
    assert (product[2, 1]-(m-1)*k**2-m**2*(k-1)).expand() == 0
    for sign in (-1, 1):
        lift = eye(4)
        for u, c in zip(targets, weights):
            n = u + sign*c*v
            lift *= eye(4) + n*n.T*form
        assert (lift-product-(2-trace)*v*e.T).expand() == zeros(4)
    print("symbolic affine relation, trace and both central increments verified")


def verify(m, k):
    assert 5 <= m < k and m % 2 and not k % 2 and gcd(m, k) == 1
    omega = Matrix([[0, 1], [-1, 0]])
    vectors = [Matrix(u) for u in ((1, 0), (-1, m), (1, k))]
    boundary = eye(2)
    periods = []
    for u in vectors:
        periods.append(boundary * u)
        boundary *= eye(2) + u * u.T * omega
    if (m, k) == (5, 6):
        assert boundary == Matrix([[203, -40], [269, -53]])
    weights = [-(m+k), m**2+(m-1)*k, m]
    assert Matrix.hstack(*periods) * Matrix(weights) == zeros(2, 1)
    assert gcd(*weights) == 1

    # Rational ambient coordinates e, e1, e2, v. Columns give the integral basis.
    e, e1, e2, v = eye(4).columnspace()
    basis = Matrix.hstack(2*v, e1+v, e2, (e+e2)/2)
    form = basis.T * (v*e.T - e*v.T + e1*e2.T - e2*e1.T) * basis
    assert form.det() == 1 and all(c.is_Integer for c in form)
    columns, matrices, products = [], [], []
    for sign in (1, -1):
        product = eye(4)
        for (x, y), weight in zip(vectors, weights):
            n = basis.inv() * (x*e1 + y*e2 + sign*weight*v)
            assert all(c.is_Integer for c in n) and n[3] == 0
            matrix = eye(4) + n * n.T * form
            assert matrix.T * form * matrix == form
            assert invariant_factors(matrix-eye(4)) == (1, 0, 0, 0)
            columns.append(n)
            matrices.append(matrix)
            product *= matrix
        products.append(product)
    assert products[0] == products[1]
    assert invariant_factors(Matrix.hstack(*columns)) == (1, 1, 1, 0)
    # Invariants of the exterior square in every characteristic.
    pairs = list(combinations(range(4), 2))
    equations = []
    for matrix in matrices:
        square = Matrix([[matrix.extract(i, j).det() for j in pairs] for i in pairs])
        equations.append(square - eye(6))
    assert invariant_factors(Matrix.vstack(*equations)) == (1, 1, 1, 1, 1, 0)
    print((m, k), "trace", boundary.trace(), "equal lifts, unimodular lattice, six widths 1")
    print("primitive rank 3 span, exterior-square invariants of dimension 1 in all characteristics")


if __name__ == "__main__":
    verify_identities()
    for pair in ((5, 6), (5, 8), (7, 8), (9, 10), (11, 18), (19, 24)):
        verify(*pair)
