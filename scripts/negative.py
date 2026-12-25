"""Certificate for the absolute first derivative and the negative sign."""
from itertools import product

from sympy import Matrix, zeros

from ajflops import disjoint
from firstjet import A, B, J, N, P, d, m
from schoen import degree


def horizontal():
    # Classes of lines avoiding the two contracted lines.
    cols = []
    for v in range(5):
        rest = [i for i in range(5) if i != v]
        i = rest[0]
        for j in rest[1:]:
            p, r = [u for u in rest if u not in (i, j)]
            for k, l in product(range(5), repeat=2):
                line = [(i, j, k), (p, r, l)]
                if disjoint(line, 0) and disjoint(line, 1):
                    cols.append([1]+[degree((q[i], q[j]+k, q[p], q[r]+l), 0)
                                     for q in (P[b] for b in B)])
    assert len(cols) == 304
    classes = Matrix(cols).T
    pivots = list(classes.rref()[1])
    assert len(pivots) == 25
    det = classes[:, pivots].det(method="domain-ge")
    assert det == -78125
    print("Disjoint lines, determinant of the first basis:", len(cols), det)


def separator():
    rhs = Matrix([25*(degree(P[b], 0)+degree(P[b], 1))-20 for b in B])
    lam = Matrix([[1, 0, 1, 0, 0, 0, 1, 0, -1, 0, 0, -1,
                   0, 1, 1, 1, -2, 1, 1, 0, 0, 2, 0, 0]])
    w = lam*N
    assert lam*d == zeros(1, 1)
    assert [(j, w[j]) for j in A if w[j]] == [
        (43, -2), (44, 1), (74, -2), (87, -1), (110, 1), (117, 1)]
    support = [[j for j in A+[125, 126] if m[j] % p == 0]
               for p in [13, 79, 43, 101, 151, 67]]
    assert support == [[43], [44], [74], [87], [110], [117]]
    left, right = sum(abs(w[j]) for j in J), lam.dot(rhs)
    assert (left, right) == (78, 80)
    print("Unique prime supports:", support)
    print("Negative sign, separating inequality:", left, "<", right)


if __name__ == "__main__":
    horizontal()
    separator()
