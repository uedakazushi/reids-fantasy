"""Finite identities for the proposed Lean reduction in research/LEAN.md.

Run with Python 3 and SymPy, without -O. No period, gluing or topology theorem
is assumed to follow from the matrix identities alone.
"""
from sympy import Matrix, expand, eye, symbols, zeros


def verify():
    J = Matrix([[0, 1], [-1, 0]])
    v = [Matrix(t) for t in ((-2, 1), (-1, 2), (1, 2), (3, 2), (3, 1), (1, 0))]
    n = [1, 1, 1, 1, 1, 19]
    corners = [Matrix(t) for t in ((1, 0), (-1, 1), (0, 1), (1, 1), (2, 1), (1, 0))]
    T = [eye(2) + m*u*u.T*J for m, u in zip(n, v)]
    product = eye(2)
    w = []
    for i, u in enumerate(v):
        if i < 5:
            # The pairing sends the right endpoint to the left projectively.
            assert Matrix.hstack(u, corners[i]).det() in (-1, 1)
            assert Matrix.hstack(u, corners[i+1]).det() in (-1, 1)
            assert Matrix.hstack(T[i]*corners[i+1], corners[i]).det() == 0
        w.append(product*u)
        product *= T[i]
    assert product == eye(2)
    assert Matrix.hstack(v[0], v[5]).det() == -1
    K = Matrix([[0, 0], [1, 0], [2, 3], [1, 7], [0, 4], [0, 0]])
    W = Matrix.hstack(*w)
    assert W*K == zeros(2)
    # In the gauge k1=k6=0 the two interior equations and the two
    # parameter columns split over Z. Columns 2,3,4,5 are numbered from 1.
    U = W[:, 1:5]
    # det(w2,w3)=-4 and det(w2,w5)=-11; combine them to get 1.
    right = zeros(4, 2)
    for i, c in ((1, -3), (3, 1)):
        pick = eye(4)[:, [0, i]]
        right += c*pick*(U*pick).adjugate()
    assert U*right == eye(2)
    assert abs(K[1:5, :].row_join(right).det()) == 1
    a, b = symbols("a b")
    k = K*Matrix([a, b])
    central = sum(k[i]**2/n[i] for i in range(6))
    central += sum(k[i]*k[j]*(w[i].T*J*w[j])[0] for j in range(6) for i in range(j))
    assert expand(central + 2*(a**2-a*b+5*b**2)) == 0
    print("side pairings, parabolic basis, central polynomial -2*(a^2-a*b+5*b^2)")

    d = [(u.T*J).row_join(K[i, :]) for i, u in enumerate(v)]
    B = [eye(4) + m*u.col_join(zeros(2, 1))*row for m, u, row in zip(n, v, d)]
    suffix = eye(4)
    R = zeros(6, 4)
    for i in reversed(range(6)):
        R[i, :] = d[i]*suffix
        suffix = B[i]*suffix
    assert suffix == eye(4)
    D = Matrix.hstack(*(m*u for m, u in zip(n, v)))
    S = Matrix([[-2, -3], [2, 4], [-1, -2], [0, 0], [0, 0], [0, 0]])
    assert D*R == zeros(2, 4) and D*S == eye(2)
    P = R.row_join(S)
    assert P.det() == 1
    inverse = P.inv()
    assert all(x.is_Integer for x in inverse) and inverse[4:, :] == D
    assert P*inverse == inverse*P == eye(6)
    print("boundary splitting [R S] and its integral inverse", P.tolist(), inverse.tolist())

    H = Matrix.hstack(*(Matrix([-K[i, 0], *v[i]]) for i in range(3)))
    assert H.det() == 1
    print("first three exterior relations", H.tolist(), "inverse", H.inv().tolist())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required. Run without -O.")
    verify()
