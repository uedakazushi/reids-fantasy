"""Exact fan and meridian identities in volume-sphere, §13 (Python 3, SymPy)."""
from sympy import Matrix, symbols


def check_fan():
    j, other, l, theta = symbols("j j_prime l theta")
    # Columns of the lattice map from the X,Y,t cover into Z,W,t.
    cover = Matrix([[1, -1, 0], [j, 19-j, 0], [0, 0, 1]])
    assert cover.det() == 19
    L = Matrix([0, 0, 0, 1])
    P = Matrix([1, 19*l+j, 1, 0])
    new = Matrix([1, 19*l+other, 1, 1])
    Q = Matrix([0, 19*l, 1, 0])
    next_Q = Q.subs(l, l+1)
    for x, y, ray in [(l, l, Q), (l+1, l, P), (l+1, l+1, next_Q)]:
        assert (cover * Matrix([x, y, 1])-ray[:3, :]).expand().is_zero_matrix
    project = Matrix([[theta, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])
    for edge, shift in [(Q, 0), (next_Q, 19)]:
        for rays, offset in [([edge, P, new], j), ([edge, new, L], other)]:
            cone = Matrix.hstack(*rays)
            assert abs(cone.extract([0, 2, 3], [0, 1, 2]).det()) == 1
            assert ((project * cone).det()**2 - (theta+offset-shift)**2).expand() == 0
    assert (19*(P+L-new)-(j-other)*(next_Q-Q)).expand().is_zero_matrix
    print("Index 19, four smooth cones, projected determinants and meridian relation verified.")


if __name__ == "__main__":
    check_fan()
