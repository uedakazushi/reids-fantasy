"""Exact lattice checks for algebraic-dimension, §11 (Python 3 and SymPy)."""
from itertools import combinations
from math import gcd

from sympy import Matrix, eye, zeros, ZZ
from sympy.matrices.normalforms import smith_normal_form


def invariant_factors(matrix):
    form = smith_normal_form(matrix, domain=ZZ)
    return tuple(abs(c) for c in form.diagonal())


def verify():
    omega = Matrix([[0, 1], [-1, 0]])
    vectors = [Matrix(u) for u in ((1, 0), (-1, 5), (1, 6))]
    boundary = eye(2)
    periods = []
    for u in vectors:
        periods.append(boundary * u)
        boundary *= eye(2) + u * u.T * omega
    assert boundary == Matrix([[203, -40], [269, -53]])
    weights = [-11, 49, 5]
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
    print("boundary trace 150, both lifts equal, unimodular lattice, six widths 1")
    print("primitive rank 3 span, exterior-square invariants of dimension 1 in all characteristics")


if __name__ == "__main__":
    verify()
