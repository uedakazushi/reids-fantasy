"""Open conditions and a tangent cone test for degree (7,11) over F_10007."""
from itertools import combinations, combinations_with_replacement
import numpy as np
from chains import P, kernel, reduce_left, require, sequence, solve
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
    require(rank(mu[:, 0].T @ gamma[:, :, 0].T % P) == 3)
    quad = np.stack([mu[:, i].T @ gamma[:, :, j].T % P
                     for i, j in combinations_with_replacement(range(3), 2)])
    values = (rows_from_seed(21, 6, 153) @ quad.reshape(6, 21) % P).reshape(21, 7, 3)
    require(rank(minors(values, 2)) == 21)
    blocks = mu[:, :3].transpose(1, 0, 2).reshape(3, 56)
    values = (rows_from_seed(15, 3, 153) @ blocks % P).reshape(15, 8, 7)
    require(rank(minors(values, 4)) == 15)
    print("Plane test: Gamma dimension 3, evaluation rank 8, relation rank 3")


def test_cone(T, mu, n, a, h):
    H = action(T, mu, np.diag([1, 1, 0, 0, 0]))
    rows = reduce_left(H.T, 104)[1]
    cols = reduce_left(H, 168)[1]
    require(len(rows) == len(cols) == 104-h)
    Q = kernel(H[:, cols].T).T
    K = kernel(H[rows])
    require(not np.any(Q @ H % P) and not np.any(H @ K % P))
    dirs = rows_from_seed(n, 25, 57).reshape(n, 5, 5)
    maps = [Q[:a] @ action(T, mu, d.T) % P @ K % P for d in dirs]
    target = list(combinations_with_replacement(range(n), 2))
    mat = np.zeros((len(target), a, n, K.shape[1]), dtype=np.int64)
    for i in range(n):
        for j in range(n):
            mat[target.index(tuple(sorted((i,j)))), :, i] = maps[j]
    require(rank(mat.reshape(len(target)*a, -1)) == len(target)*a)
    print("Tangent cone ranks", len(rows), len(target)*a)



def determinant(matrix):
    """Modular determinant by row elimination."""
    a = matrix.copy() % P
    value = 1
    for j in range(len(a)):
        nz = np.flatnonzero(a[j:, j])
        if len(nz) == 0:
            return 0
        i = int(nz[0]) + j
        if i != j:
            a[[i, j]] = a[[j, i]]
            value = -value
        value = value * int(a[j, j]) % P
        a[j] = a[j] * pow(int(a[j, j]), -1, P) % P
        a[j+1:] = (a[j+1:] - a[j+1:, j, None]*a[j]) % P
    return value


def test_jets(W):
    """Jets on span(e0, e1+z e2). All 13 rows have total degree bound 15."""
    import sympy as sp

    def jets(z, infinity=False):
        mat = np.zeros((13, 35), dtype=np.int64)
        for i, m in enumerate(monomials(3)):
            if infinity:
                m = tuple({1: 2, 2: 1}.get(j, j) for j in m)
            if max(m) <= 2:
                mat[3-m.count(0), i] = z**m.count(2)
            for j, x in enumerate(m):
                n = m[:j]+m[j+1:]
                if x >= 2 and max(n) <= 2:
                    mat[4+3*(x-2)+2-n.count(0), i] += z**n.count(2)
        return mat @ W % P

    x = sp.Symbol('x')

    def interpolate(values):
        n = len(values)
        mat = np.array([[pow(i, j, P) for j in range(n)] for i in range(n)])
        coeff = solve(mat, np.array(values)[:, None])[:, 0]
        return sp.Poly(sum(int(v)*x**i for i, v in enumerate(coeff)), x, modulus=P)

    samples = [jets(i) for i in range(46)]
    D = interpolate([determinant(m) for m in samples[:16]])
    arr = [[(-1)**j * determinant(np.delete(m[:, 1:], j, axis=0))
            for j in range(4, 13)] for m in samples]
    E = interpolate([determinant(m.reshape(3, 3)) for m in np.array(arr)])
    require(D.degree() == 12 and E.degree() == 34 and D.gcd(E).degree() == 0)
    require(rank(jets(0, True)) == 13)
    print("Septic first jets: degrees 12, 34, gcd 1, infinity rank 13")


def direction_matrix(A, B, D, E):
    """Two auxiliary variables for Y = y0 D + y1 E, with three rows omitted."""
    s = np.eye(4, 3, dtype=np.int64)
    t = np.eye(4, 3, -1, dtype=np.int64)
    I = np.eye(3, dtype=np.int64)
    I2 = np.eye(2, dtype=np.int64)
    top = np.kron(I2, np.kron(I, np.column_stack([A, B])))
    rel = np.delete(np.kron(s, B) - np.kron(t, A), [0, 9, 26], axis=0)

    def mul(Y):
        mat = np.column_stack([np.kron(s, Y), np.kron(t, Y)])
        return np.delete(mat, [0, 9, 26], axis=0)

    block = (np.kron(np.eye(3, 2, dtype=np.int64), mul(D))
             + np.kron(np.eye(3, 2, -1, dtype=np.int64), mul(E)))
    return np.block([[top, np.zeros((48, 63), dtype=np.int64)],
                     [block, np.kron(I, rel)]]) % P


def test_directions(mu):
    A, B, C, D, E = mu.transpose(1, 0, 2)
    require(rank(A) == 7)
    F = direction_matrix(A, B, D, E)
    G = (direction_matrix(A, B+C, D, E) - F) % P
    require(rank(direction_matrix(A, C, D, E)) == 135)
    # For z != 0 quotient by the image of zG on the kernel of F.
    for step in range(7):
        cols = reduce_left(F, F.shape[1])[1]
        require(len(cols) == F.shape[0] == 135-12*step)
        image = G @ kernel(F) % P
        require(rank(image) == 12)
        quotient = kernel(image.T).T
        F = quotient @ F[:, cols] % P
        G = quotient @ G[:, cols] % P
    require(F.shape == (51, 63) and rank(F) == 51 and rank(G) == 21)
    H = G @ solve(F, np.eye(51, dtype=np.int64)) % P
    require(not np.any((G-H@F) % P) and not np.any(H@H % P))
    print("Direction pencil: seven 12-row quotients, nilpotent remainder, infinity rank 135")


def syzygies(A):
    require(rank(restriction(A, 3)) == 22)
    require(rank(restriction(A, 2)) == 15)
    W = kernel(restriction(A, 3))
    mat = np.zeros((70, 65), dtype=np.int64)
    for i in range(5):
        for j, m in enumerate(monomials(3)):
            mat[monomials(4).index(tuple(sorted((i,)+m))), i::5] = W[j]
    rows = reduce_left(mat.T, 70)[1]
    require(len(rows) == 41)
    T = kernel(mat[rows]).reshape(13, 5, 24)
    return W, T


def test_five(A, mu):
    divisor = np.array([1])
    for i in range(5):
        divisor = np.convolve(divisor, [-i, 1]) % P
    for i in [3, 4]:
        A[i] = np.convolve(divisor, A[i, :3]) % P
    T = syzygies(A)[1]
    H = action(T, mu, np.diag([1, 1, 1, 0, 0]))
    rows = reduce_left(H.T, 104)[1]
    cols = reduce_left(H, 168)[1]
    require(len(rows) == len(cols) == 99)
    Q, K = kernel(H[:, cols].T).T, kernel(H[rows])
    dirs = np.eye(25, dtype=np.int64).reshape(25, 5, 5)
    maps = [(Q @ action(T, mu, d.T) % P @ K % P).ravel() for d in dirs]
    require(rank(np.stack(maps)) == 9)
    print("Five points: ranks 99 and 9")


def maximal_minors(batch):
    """All row-deletion minors, with modular pivoting in each matrix."""
    inv = np.array([0] + [pow(i, -1, P) for i in range(1, P)])
    out = np.zeros((len(batch), batch.shape[1]), dtype=np.int64)
    idx = np.arange(len(batch))
    for j in range(batch.shape[1]):
        mat = np.delete(batch, j, axis=1)
        det = np.ones(len(batch), dtype=np.int64)
        for k in range(batch.shape[2]):
            i = np.argmax(mat[:, k:, k] != 0, axis=1) + k
            det = np.where(i == k, det, -det)
            mat[idx, k], mat[idx, i] = mat[idx, i], mat[idx, k].copy()
            det = det * mat[:, k, k] % P
            scale = mat[:, k+1:, k] * inv[mat[:, k, k, None]] % P
            mat[:, k+1:, k+1:] = (mat[:, k+1:, k+1:] -
                                    scale[:, :, None]*mat[:, None, k, k+1:]) % P
        out[:, j] = det
    return out


def test_pencils(mu):
    A, B, C, D, E = mu.transpose(1, 0, 2)
    N = kernel(np.column_stack([A, B]))
    Q = kernel(np.vstack([B, -A]).T).T
    H = np.stack([Q @ np.kron(np.eye(2, dtype=np.int64), Y) % P @ N % P
                  for Y in (C, D, E)])
    vals = (rows_from_seed(28, 3, 768) @ H.reshape(3, 54) % P).reshape(28, 9, 6)
    require(rank(minors(vals, 6)) == 28)

    pairs = list(combinations(range(4), 2))
    R = np.zeros((4, 8, 6, 7), dtype=np.int64)
    for i, (j, k) in enumerate(pairs):
        R[j, :, i] = mu[:, k]
        R[k, :, i] = -mu[:, j]
    K = kernel(R.reshape(32, 42)).reshape(6, 7, 10)
    H = np.zeros((4, 4, 7, 10), dtype=np.int64)
    for i, (j, k) in enumerate(pairs):
        H[j, k], H[k, j] = K[i], -K[i]
    X = (rows_from_seed(220, 4, 768) @ H.reshape(4, 280) % P).reshape(220, 28, 10)
    out = []
    for i in range(3):
        J = rows_from_seed(10, 28, 493+i) @ X % P
        for j in range(10):
            out.append(maximal_minors(np.delete(J, j, axis=2)))
    require(rank(np.column_stack(out)) == 220)

    coeff = rows_from_seed(435, 3, 847)
    blocks = mu[:, :3].transpose(1, 0, 2).reshape(3, 56)
    out = []
    for i in range(8):
        vals = np.cross(coeff[:, None, :], rows_from_seed(4, 3, 87+i)) % P
        mat = (vals.reshape(-1, 3) @ blocks % P).reshape(-1, 8, 7)
        out.append(minors(maximal_minors(mat).reshape(-1, 4, 8), 4))
    require(rank(np.column_stack(out)) == 435)
    print("Pencil and Koszul tests: ranks 28, 220 and 435")


def run():
    A, B = curve(7, sequence(7000)), curve(11, sequence(11000))
    W, T = syzygies(A)
    mu = multiplication(B)
    test_plane(mu)
    pencil = np.stack([(mu[:, 0]+i*mu[:, 1]) % P for i in range(8)])
    require(rank(minors(pencil, 7)) == 8)
    test_cone(T, mu, 4, 11, 11)
    test_cone(T, mu, 6, 11, 11)
    secant = A.copy()
    secant[:, 0] = [1, 0, 0, 0, 0]
    W2, T2 = syzygies(secant)
    J = W2[[i for i, m in enumerate(monomials(3)) if max(m) <= 1]]
    Y = W2[[monomials(3).index((0, 0, j)) for j in (2, 3, 4)]]
    require(rank(J) == 3 and rank(np.vstack([J, Y])) == 5)
    test_cone(T2, mu, 6, 10, 12)
    test_five(A.copy(), mu)
    test_pencils(mu)
    test_jets(W)
    test_directions(mu)


if __name__ == '__main__':
    run()
