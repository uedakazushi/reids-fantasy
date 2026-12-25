"""Common conics and the rational equivalence of exceptional curves."""
from itertools import combinations
from sympy import Matrix, ones
from sympy.matrices.normalforms import hermite_normal_form
from schoen import B, P, Q, key


def lattice_index(rows):
    H = hermite_normal_form(rows.T)
    assert H.is_square
    return abs(H.det(method="domain-ge"))


def check_conics():
    # Let signed E_p have degree Q[q,p] on the strict transform of Q_q.
    # A conic yields H (Q_q - Q_r) = -sum R[p] E_p in CH^2.
    X = Q[:,B]
    rel, divs = [], []
    for q, a in enumerate(P):
        for i,j in combinations(range(5),2):
            y = list(a)
            y[i] += 1
            y[j] -= 1
            r = key([(t-y[-1])%5 for t in y])
            support = [p for p in range(125) if Q[q,p] and Q[r,p]]
            assert len(support)==6 and all(Q[q,p]==-Q[r,p] for p in support)
            row = [0]*125
            for p in support:
                row[p] = Q[q,p]
            assert sum(row)==0
            rel.append(row)
            divs.append([Q[q,p]-Q[r,p] for p in B])
    R = Matrix(rel)
    Y = Matrix(divs)
    A = R*X
    # Columns B are a basis of the column space of Q, so checking
    # the degrees of a sum of divisors on these columns suffices.
    T = (A.T*A).inv()*(A.T*Y)
    assert A*T==Y
    assert lattice_index(R[:,:-1])==5**14
    assert lattice_index(A)==5**13
    assert lattice_index(X[1:,:]-ones(124,1)*X[0,:])==5
    print("Common conics: lattice indices 5^14, 5^13, 5. Kernel index 25.")


if __name__ == "__main__":
    check_conics()
