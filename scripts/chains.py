"""Finite-field certificates for all Euclidean steps, over F_10007.

Python 3.10+ and NumPy.  No stochastic choices or floating point operations.
Indices of the columns are nondecreasing five-tuples, in lexicographic order.
"""
from itertools import combinations_with_replacement
from math import gcd
import numpy as np

P = 10007
LIMIT = 24
MON = list(combinations_with_replacement(range(5), 5))


def require(ok):
    if not ok:
        raise AssertionError("certificate failed")


def reduce_left(matrix, cols):
    """Reduce the first cols columns and apply all row operations to the rest."""
    work = matrix.copy() % P
    pivots = []
    for j in range(cols):
        k = len(pivots)
        indices = np.flatnonzero(work[k:, j])
        if not len(indices):
            continue
        i = k + int(indices[0])
        work[[i, k]] = work[[k, i]]
        work[k] = work[k] * pow(int(work[k, j]), -1, P) % P
        factors = work[:, j].copy()
        factors[k] = 0
        work[:, j:] = (work[:, j:] - factors[:, None]*work[k, j:]) % P
        pivots.append(j)
        if len(pivots) == work.shape[0]:
            break
    return work, pivots


def kernel(matrix):
    rows, cols = matrix.shape
    red, piv = reduce_left(matrix, cols)
    require(len(piv) == rows)
    free = sorted(set(range(cols)) - set(piv))
    basis = np.zeros((cols, len(free)), dtype=np.int64)
    basis[free] = np.eye(len(free), dtype=np.int64)
    basis[piv] = (-red[:, free]) % P
    require(not np.any(matrix @ basis % P))
    return basis


def solve(matrix, rhs):
    red, piv = reduce_left(np.column_stack((matrix, rhs)), matrix.shape[1])
    require(len(piv) == matrix.shape[0])
    solution = np.zeros((matrix.shape[1], rhs.shape[1]), dtype=np.int64)
    solution[piv] = red[:, matrix.shape[1]:]
    require(not np.any((matrix @ solution - rhs) % P))
    return solution


def sequence(seed):
    while True:
        seed = 48271 * seed % 2147483647
        yield seed % P


def branch(degree, tangent, stream):
    curve = np.zeros((5, degree+1), dtype=np.int64)
    curve[0, 0] = curve[tangent, 1] = 1
    for i in range(5):
        for j in range(2, degree+1):
            curve[i, j] = next(stream)
    # values and derivatives of homogeneous monomials as polynomials on P^1
    cache = {(): np.array([1], dtype=np.int64)}

    def value(mon):
        if mon not in cache:
            cache[mon] = np.convolve(value(mon[:-1]), curve[mon[-1]]) % P
        return cache[mon]

    if degree in (10, 11):
        cubics = np.stack([value(m) for m in combinations_with_replacement(range(5), 3)], axis=1)
        require(len(reduce_left(cubics, 35)[1]) == 3*degree+1)
    restriction = np.stack([value(m) for m in MON], axis=1)
    grad = np.zeros((5, 4*degree+1, len(MON)), dtype=np.int64)
    for j, m in enumerate(MON):
        for i, k in enumerate(m):
            grad[k, :, j] += value(m[:i]+m[i+1:])
    return degree, 3-tangent, restriction, grad % P


def analyze(data, basis, form, check_output):
    d, other, restriction, grad = data
    # J maps the five coordinate variations to the derivative along the curve.
    J = np.zeros((5*d+1, 5*(d+1)), dtype=np.int64)
    df = grad @ form % P
    for j in range(d+1):
        J[j:j+4*d+1, j::d+1] = df.T
    # K_Q = (partial_other Q)(curve)/t for Q in the kernel.
    dq = grad @ basis % P
    require(not np.any(dq[other, 0]))
    K = np.zeros((5*d+1, basis.shape[1]), dtype=np.int64)
    K[:4*d] = dq[other, 1:]
    k = np.zeros((5*d+1, 1), dtype=np.int64)
    k[:4*d, 0] = df[other, 1:]
    sol = solve(J, np.column_stack((k, restriction)))
    # First column is w, the rest give a right inverse applied to all quintics.
    if check_output:
        gap = K.copy()
        for j in range(d+1):
            gap[j:j+4*d+1] -= (sol[j::d+1, 0] @ dq.transpose(1, 0, 2)) % P
        _, piv = reduce_left(gap, gap.shape[1])
        require(len(piv) == 5*d+1)
    return sol[3*(d+1)::d+1]


def verify(a, b):
    seq = sequence(100*a+b)
    A, B = branch(a, 1, seq), branch(b, 2, seq)
    basis = kernel(np.vstack((A[2], B[2][1:])))
    require(len(reduce_left(A[3][3:5, 0] @ basis % P, basis.shape[1])[1]) == 2)
    form = basis @ np.array([next(seq) for _ in range(basis.shape[1])], dtype=np.int64) % P
    difference = (analyze(A, basis, form, 2*a+b <= LIMIT)
                  - analyze(B, basis, form, a+2*b <= LIMIT)) % P
    coord = int(np.argmax(difference[:, 0] != 0))
    require(difference[coord, 0] != 0)
    functional = dict(zip(MON, difference[coord, 1:]))
    flat = np.array([[functional[tuple(sorted((i,)+m))]
                      for m in combinations_with_replacement(range(5), 4)]
                     for i in range(5)], dtype=np.int64)
    _, piv = reduce_left(flat, flat.shape[1])
    require(len(piv) >= 2)


def run():
    require(all(P % j for j in range(2, 101)))
    pairs = {(a, b) for a in range(1, LIMIT+1) for b in range(a, LIMIT+1) if a+b <= LIMIT}
    reached = set()
    targets = set()
    steps = 0
    for a, b in sorted(pairs, key=lambda x: (sum(x), x)):
        if 2*a+b > LIMIT and a != b:
            continue
        try:
            verify(a, b)
        except AssertionError as exc:
            raise AssertionError((a, b)) from exc
        steps += 1
        if a != b:
            require((a, b) in targets)
        reached.add((a, b))
        for c in (a, b):
            if a+b+c <= LIMIT:
                require(gcd(a, b) == gcd(c, a+b))
                reached.add((c, a+b))
                targets.add((c, a+b))
    require(reached == pairs)
    primitive = {(a, b) for a, b in pairs if gcd(a, b) == 1}
    print(f"{steps} chains, {len(reached)} pairs, {len(primitive)} coprime,"
          f" {len({a*a+b*b for a,b in primitive})} different primitive widths")


if __name__ == "__main__":
    run()
