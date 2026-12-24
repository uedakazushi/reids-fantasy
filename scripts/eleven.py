"""Open conditions and a tangent cone test for degree (7,11) over F_10007."""
from itertools import combinations, combinations_with_replacement
import numpy as np
from chains import P, kernel, reduce_left, require, sequence
from incidence import curve, monomials, restriction
from eight import rank, rows_from_seed, minors
from nine import multiplication, action


def test_plane(mu):
    R = np.zeros((3, 7, 3, 8), dtype=np.int64)
    for i, (x, y) in enumerate(combinations(range(3), 2)):
        R[i, :, x] = mu[:, y].T
        R[i, :, y] = -mu[:, x].T
    gamma = kernel(R.reshape(21, 24)).reshape(3, 8, 3)
    ev = gamma.transpose(1, 0, 2).reshape(8, 9)
    require(rank(kernel(ev).reshape(3, 3)) == 3)
    print("Plane test: Gamma dimension 3, evaluation rank 8, relation rank 3")


def test_cone(T, mu):
    H = action(T, mu, np.diag([1, 1, 0, 0, 0]))
    rows = reduce_left(H.T, 104)[1]
    cols = reduce_left(H, 168)[1]
    require(len(rows) == len(cols) == 93)
    Q = kernel(H[:, cols].T).T
    K = kernel(H[rows])
    require(not np.any(Q @ H % P) and not np.any(H @ K % P))
    dirs = rows_from_seed(4, 25, 57).reshape(4, 5, 5)
    maps = [Q @ action(T, mu, d.T) % P @ K % P for d in dirs]
    target = list(combinations_with_replacement(range(4), 2))
    mat = np.zeros((10, 11, 4, 75), dtype=np.int64)
    for i in range(4):
        for j in range(4):
            mat[target.index(tuple(sorted((i,j)))), :, i] = maps[j]
    require(rank(mat.reshape(110, 300)) == 110)
    print("Tangent cone test: rank 93, degree-two matrix rank 110")


def run():
    A, B = curve(7, sequence(7000)), curve(11, sequence(11000))
    require(rank(restriction(A, 2)) == 15)
    W = kernel(restriction(A, 3))
    mat = np.zeros((70, 65), dtype=np.int64)
    for i in range(5):
        for j, m in enumerate(monomials(3)):
            mat[monomials(4).index(tuple(sorted((i,)+m))), i::5] = W[j]
    rows = reduce_left(mat.T, 70)[1]
    require(len(rows) == 41)
    T = kernel(mat[rows]).reshape(13, 5, 24)
    mu = multiplication(B)
    test_plane(mu)
    pencil = np.stack([(mu[:, 0]+i*mu[:, 1]) % P for i in range(8)])
    require(rank(minors(pencil, 7)) == 8)
    test_cone(T, mu)


if __name__ == '__main__':
    run()
