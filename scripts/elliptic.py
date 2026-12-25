"""Integral certificates for the elliptic pencil and the two series on M_2."""
from itertools import combinations, permutations
from sympy import Matrix, factorint, ones, zeros
from schoen import B, P, Q, degree, key, parity


I = [38, 39, 42, 44, 66, 69, 86, 89]
on_quadric = [p for p in range(125) if Q[0, p]]
assert len(on_quadric) == 24 and set(I) <= set(on_quadric)
assert Q[B, on_quadric].det(method='domain-ge') == 125
assert all(any(Q[:, p]) for p in range(125))


def dot_counts(i, j):
    exponents = [(x+y) % 5 for x, y in zip(P[i], P[j])]
    return [exponents.count(x) for x in range(5)]


def coplanar(indices):
    # Sum of the four first coordinates determines the last one.
    terms = [0]*5
    for a in permutations(range(4)):
        terms[sum(P[i][j] for i, j in zip(indices, a)) % 5] += parity((*a, 4))
    return len(set(terms)) == 1


assert all(len(set(dot_counts(i, j))) > 1 for i, j in combinations(I, 2))
planes = [''.join('ABCDEFGH'[i] for i in s) for s in combinations(range(8), 4)
          if coplanar([I[i] for i in s])]
assert planes == ['ABCD', 'ABEF', 'ABGH', 'ACEG', 'BDFH', 'CDEF', 'CDGH', 'EFGH']
assert [i for i in on_quadric if P[i][0] == 1] == I[:4]+[47, 48]
print('Coplanar subsets:', planes)

# A column records intersections with the 125 quadrics, not the degree.
neighbours = []
for i, j in permutations(range(5), 2):
    a = [int(i == k)-int(j == k) for k in range(5)]
    neighbours.append(key([(x-a[-1]) % 5 for x in a]))
assert len(set(neighbours)) == 20
assert ones(1, 20)*Q[neighbours, :] == -5*Q[0, :]
assert all(sum(abs(Q[r, p]) for r in neighbours) == 5 for p in on_quadric)
assert all(Q[r, p] in (0, -Q[0, p]) for r in neighbours for p in on_quadric)
hyperplane = (4*ones(125, 1)-Q*Q[0, :].T)/5
exceptional = Matrix.hstack(*[-Q[0, i]*Q[:, i] for i in I])
fibre = 2*hyperplane-exceptional*ones(8, 1)
L1, L2 = [Matrix([degree(p, j) for p in P]) for j in (1, 2)]
assert L1[0] == L2[0] == 0


def translation(vec, base):
    assert base >= 4 and vec[base] == 0 and sum(vec) == 0
    assert all(sum(vec[i] for i in range(8) if 'ABCDEFGH'[i] in s) == 0
               for s in planes)
    norm = sum(x*x for x in vec)
    assert norm % 2 == 0
    return Matrix.hstack(exceptional[:, base], exceptional*Matrix(vec),
                         (norm//2)*(fibre-4*L1))


def check_width():
    indices = [47, 0, 1, 5, 11, 14, 20, 22, 24, 27, 29, 36,
               43, 50, 53, 55, 56, 64, 70, 78, 95, 103, 104, 124]
    assert set(indices) & set(on_quadric) == {47}
    M = Q[B, indices]
    assert M.det(method='domain-ge') == 1
    x = translation([1, -1, -1, 1, 0, 0, 0, 0], 4)
    C = M.inv()*x[B, :]
    assert Q[:, indices]*C == x and all(t.is_Integer for t in C)
    assert list(C[0, :]) == [-1, 0, 0]
    assert all(a+b+c != 0 and 4*abs(c) > abs(a)+2*abs(b) for a, b, c in C[1:, :].tolist())
    assert C.T*C == Matrix([[10, 6, 20], [6, 16, 26], [20, 26, 640]])
    G = C.T*C
    width = [1+G[0, 0], 2*G[0, 1], G[1, 1]+2*G[0, 2], 2*G[1, 2], 64+G[2, 2]]
    assert width == [11, 12, 56, 52, 704]
    print('Columns of C:', C.T.tolist())
    print('Width in ascending powers:', width)

    # Interlaced sequence of disjoint neighbouring sections (B,C,F on Q0).
    alt = hyperplane-exceptional[:, [1, 2, 5]]*ones(3, 1)-2*L1
    y = Matrix.hstack(alt, x[:, 1]+x[:, 2], x[:, 2])
    D = M.inv()*y[B, :]
    assert Q[:, indices]*D == y and all(t.is_Integer for t in D)
    assert list(D[0, :]) == [-1, 0, 0]
    assert all(a*c >= 0 and b*c > 0 for a, b, c in D[1:, :].tolist())
    assert D.T*D == Matrix([[70, 207, 186], [207, 708, 666], [186, 666, 640]])
    print('Bridge Gram matrix:', (D.T*D).tolist())


def check_fixed():
    indices = [47, 48, 3, 74, 28, 46, 55, 60, 105, 49, 75, 29,
               50, 21, 35, 88, 94, 112, 104, 101, 65, 124, 91, 93]
    assert set(indices) & set(on_quadric) == {47, 48}
    M = Q[B, indices]
    assert M.det(method='domain-ge') == -1
    v = [-20, 20, 107, -107, -87, 87, 0, 0]
    x = translation(v, 6)
    assert sum(z*z for z in v) == 38836
    m, q = zeros(125, 1), zeros(125, 1)
    for i, z in zip(indices, M.inv()*(L1-L2)[B, :]):
        m[i] = z
    for i, z in zip(I, v):
        q[i] = -Q[0, i]*z
    assert Q*q == x[:, 1]
    for i, z in zip(indices, -M.inv()*x[B, 1]):
        q[i] = z
    assert Q*m == L1-L2 and m.dot(m)+2 == 245 and all(m[indices, :])
    assert Q*q == zeros(125, 1) and sum(q) == q.dot(m) == 0
    assert Q[0, 47]*m[47] == -Q[0, 48]*m[48] == -2
    primes = sorted({p for i in indices for p in factorint(abs(m[i]))})
    logs = [sum(q[i]*m[i]*factorint(abs(m[i])).get(p, 0) for i in indices)
            for p in primes]
    assert primes == [2, 3, 5] and logs == [662, -303, -470]
    print('Width 245. Exceptional coefficients of m and q on T:')
    print(list(m[indices, :]), list(q[indices, :]))
    # Multiplication by P_i dot P_j on Z[zeta_5], basis 1,zeta,zeta^2,zeta^3.
    for i in I[:4]:
        for j in (47, 48):
            a = dot_counts(i, j)
            assert Matrix(4, 4, lambda r, s: a[(r-s) % 5]-a[(4-s) % 5]).det() == 25
    print('Prime logarithms:', logs, 'All eight cyclotomic norms: 25')


if __name__ == '__main__':
    check_width()
    check_fixed()
