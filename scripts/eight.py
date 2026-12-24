"""Linear syzygies and deficiency modules for rational octics in P^4."""
from itertools import combinations, islice, permutations
from math import comb

import numpy as np
from chains import P, kernel, reduce_left, require, sequence
from incidence import curve, monomials, restriction


def rows_from_seed(n, p, seed):
    return np.array(list(islice(sequence(seed), n*p)), dtype=np.int64).reshape(n, p)


def rank(mat):
    return len(reduce_left(mat, mat.shape[1])[1])


def linear_syzygies(B):
    basis = kernel(restriction(B, 3))
    four = monomials(4)
    mat = np.zeros((70, 50), dtype=np.int64)
    for i in range(5):
        for j, m in enumerate(monomials(3)):
            mat[four.index(tuple(sorted((i,)+m))), i::5] = basis[j]
    rows = reduce_left(mat.T, 70)[1]
    require(len(rows) == 37)
    T = kernel(mat[rows]).reshape(10, 5, 13)
    require(not np.any(mat @ T.reshape(50, 13) % P))
    prod = np.zeros((10, 15, 65), dtype=np.int64)
    for i in range(5):
        for j in range(5):
            prod[:, monomials(2).index(tuple(sorted((i,j)))), i::5] += T[:, j]
    require(rank(prod.reshape(150, 65)) == 65)
    require(rank(np.vstack((T[0], T[1]))) >= 6)
    return T


def minors(matrices, k):
    # Each input has axes (evaluation point, row, column).
    rows = np.array(list(combinations(range(matrices.shape[1]), k)))
    cols = np.array(list(combinations(range(matrices.shape[2]), k)))
    out = np.zeros((len(matrices), len(rows), len(cols)), dtype=np.int64)
    for pi in permutations(range(k)):
        sign = (-1)**sum(x > y for i, x in enumerate(pi) for y in pi[i+1:])
        term = np.ones_like(out)
        for i, j in enumerate(pi):
            term = term * matrices[:, rows[:, i, None], cols[None, :, j]] % P
        out += sign * term
    return (out % P).reshape(len(matrices), -1)


def deficiency(B):
    dual_L = kernel(B).T
    dual_M = kernel(restriction(B, 2).T).T
    idx = reduce_left(dual_L, 9)[1]
    mult = np.stack([dual_M[:, j:j+9] @ B.T % P for j in idx], axis=2)
    require(mult.shape == (2, 5, 4))
    pencil = np.stack([(mult[0]+x*mult[1]) % P for x in range(5)])
    require(rank(minors(pencil, 4)) == 5)


def run():
    B = curve(8, sequence(643*8))
    deficiency(B)
    T = linear_syzygies(B)
    for q, p in [(1, 10), (2, 7), (3, 5), (4, 3)]:
        space = rows_from_seed(p, 10, 100*p+q)
        require(rank(space) == p)
        n = comb(p+q, q+1)
        values = rows_from_seed(n, p, 9021+p) @ space % P
        matrices = (values @ T.reshape(10, 65) % P).reshape(n, 5, 13)
        require(rank(minors(matrices, q+1)) == n)
        print('Octic syzygies: rank <=', q, 'avoided on P^'+str(p-1), 'using', n, 'independent minors')


if __name__ == '__main__':
    run()
