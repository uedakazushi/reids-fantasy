"""Exact rank checks for octic/nonic comparison over F_10007."""
from itertools import combinations_with_replacement
import numpy as np
from chains import P, kernel, reduce_left, require, sequence, solve
from eight import linear_syzygies, minors, rank, rows_from_seed
from incidence import curve, monomials, restriction


def multiplication(curve_matrix):
    n = curve_matrix.shape[1]
    dual_L = kernel(curve_matrix).T
    dual_M = kernel(restriction(curve_matrix, 2).T).T
    idx = reduce_left(dual_L, n)[1]
    return np.stack([dual_M[:, j:j+n] @ curve_matrix.T % P for j in idx], axis=2)


def nonic_syzygies(curve_matrix):
    W = kernel(restriction(curve_matrix, 3))
    mat = np.zeros((70, 35), dtype=np.int64)
    for i in range(5):
        for j, m in enumerate(monomials(3)):
            mat[monomials(4).index(tuple(sorted((i,)+m))), i::5] = W[j]
    rows = reduce_left(mat.T, 70)[1]
    require(len(rows) == 33)
    T = kernel(mat[rows]).reshape(7, 5, 2)
    require(not np.any(mat @ T.reshape(35, 2) % P))
    K = kernel(T.reshape(7, 10)).reshape(5, 2, 3)
    require(rank(K.reshape(5, 6)) == 5)
    return T, K


def action(T, mu, g):
    moved = np.einsum('mvl,vw->mwl', mu, g) % P
    shape = T.shape[0]*mu.shape[0], T.shape[2]*mu.shape[2]
    return np.einsum('wvt,mvl->wmtl', T, moved).reshape(shape) % P


def transverse_test(T):
    # A line avoiding the octic. Only the octic enters this check.
    x, y = rows_from_seed(2, 5, 998)
    I = np.eye(5, dtype=np.int64)
    Dx, Dy = [np.einsum('wit,i->wt', T, z) % P for z in (x, y)]
    H = (np.kron(Dx, I[:4]) + np.kron(Dy, I[1:])) % P
    rows, cols = reduce_left(H.T, 40)[1], reduce_left(H, 65)[1]
    require(len(rows) == len(cols) == 39)
    left, right = kernel(H[:, cols].T), kernel(H[rows])
    matrices = []
    for E in np.eye(20, dtype=np.int64).reshape(20, 4, 5):
        diff = np.kron(T[:, 0, :], E)
        matrices.append((left.T @ diff % P @ right % P).ravel())
    require(rank(np.stack(matrices)) == 18)
    print("Rank-two point: matrix rank 39, derivative rank 18")


def test_plane(T, mu):
    maps = [action(T, mu, g) for g in rows_from_seed(3, 25, 289).reshape(3, 5, 5)]
    src = list(combinations_with_replacement(range(3), 3))
    tgt = list(combinations_with_replacement(range(3), 4))
    mat = np.zeros((len(tgt), 40, len(src), 65), dtype=np.int64)
    for i, m in enumerate(src):
        for j, block in enumerate(maps):
            mat[tgt.index(tuple(sorted(m+(j,)))), :, i, :] = block
    require(rank(mat.reshape(600, 650)) == 600)
    print("P^2: degree-four matrix has rank 600")


def run():
    B = curve(8, sequence(643*8))
    A = curve(9, sequence(643*9))
    T8 = linear_syzygies(B)
    T9, K = nonic_syzygies(A)
    mu8, mu9 = multiplication(B), multiplication(A)
    test_plane(T8, mu9)
    transverse_test(T8)
    require(rank(mu9.transpose(0, 2, 1).reshape(20, 5)) == 5)

    # A pencil of 4 by 5 matrices, and the first derivative test.
    Y = rows_from_seed(2, 5, 1)
    U = np.einsum('mvl,kv->kml', mu9, Y) % P
    require(rank(minors(np.stack([(U[0]+y*U[1]) % P for y in range(5)]), 4)) == 5)
    ell = kernel(U[0])[:, 0]
    require(rank(np.einsum('mvl,l->mv', mu9, ell) % P) == 4)
    print("Pencil of multiplication maps and map at a kernel vector: ranks 5, 4")

    # Columns ordered by (j, i) with i changing first.
    X = np.einsum('mvl,il->vmi', mu8, rows_from_seed(2, 4, 109)) % P
    Z = np.einsum('vik,jk->vji', K, rows_from_seed(2, 3, 98)) % P
    X = np.column_stack((X.reshape(5, 4), [1, 0, 0, 0, 0]))
    Z = np.column_stack((Z.reshape(5, 4), [1, 0, 0, 0, 0]))
    require(rank(X) == rank(Z) == 5)
    f = solve(X.T, Z.T).T
    g = solve(f.T, np.eye(5, dtype=np.int64))
    require(rank(action(T9, mu8, f.T)) == 7)
    require(rank(action(T8, mu9, g)) == 40)
    print("Incidence example: reverse rank 7, forward rank 40")


if __name__ == '__main__':
    run()
