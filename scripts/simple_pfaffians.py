"""Check the five-point classification in simple-pfaffians.tex, §§4, 7, 8.

Examples are constructed over the integers. In addition to checking the
Pfaffians symbolically, compute the infinitesimal matrix quotient in
F_1009[w]/(w^precision). Neither the classification nor any assertion about
all exponents relies on these finite-field tests.
"""
from itertools import combinations, combinations_with_replacement
from collections import Counter

import numpy as np
import sympy as sp

from pfaffian_boundaries import alternating, pfaffians


PRIME = 1009
t, w, a, b, c, d = sp.symbols("t w a b c d")
variables = sp.symbols("x y z u v")
entries = [12, 13, 14, 15, 23, 24, 25, 34, 35, 45]
indices = list(combinations(range(5), 2))
roots = (1, 2, 3, 4, 5)


def cases(bound):
    one = (1, "A", 1)
    doubles = [(2, "D", k) for k in range(1, bound+1)]
    triples = [(3, s, 0) for s in "ADE"]
    yield (one,)*5
    for double in doubles:
        yield (double, one, one, one)
    for pair in combinations_with_replacement(doubles, 2):
        yield (*pair, one)
    for triple in triples:
        yield (triple, one, one)
        for double in doubles:
            yield (triple, double)
    for s in "AD":
        yield ((4, s, 0), one)
        yield ((5, s, 0),)


def invariants(tag):
    length, label, k = tag
    if length == 2:
        return k+2, 1+(k-1)//2
    if label == "E":
        return 7, 3
    return 2*length-(label == "A"), length-1


def model(tags):
    """Return P, B, the matrix, and the four defining linear functionals."""
    assert sum(n for n, _, _ in tags) == 5
    poly = sp.Poly(sp.prod((t-r)**n for r, (n, _, _) in zip(roots, tags)), t)
    D1 = sum(z*poly.nth(j) for j, z in enumerate([a, b, c, d]))
    D2, D3 = poly.nth(4)*d, poly.nth(5)*d
    L = alternating({12: D3, 13: -D2, 14: a, 15: b, 23: D1, 24: b, 25: c,
                     34: c, 35: d})
    basis = sp.Matrix([L[i, j] for i, j in indices]).jacobian([a, b, c, d]).T
    assert basis.rank() == 4
    # Five Pfaffians give the cubic and the last factor P.
    q = pfaffians(L)
    D = {a: 1, b: t, c: t**2, d: t**3}
    assert sp.expand(q[0].subs(D)) == poly.as_expr()
    assert sp.expand(q[1].subs(D)) == sp.expand(t*poly.as_expr())
    assert set(q[2:]) == {-a*c+b**2, -a*d+b*c, -b*d+c**2}

    B = 0
    for r, (length, label, k) in zip(roots, tags):
        if length == 1:
            continue
        factor = sp.prod((t-s)**2 for s, other in zip(roots, tags) if other[0] > 1 and r != s)
        if length == 2:
            factor *= w**k
        elif label == "E":
            factor *= w**2
        elif label == "D":
            factor *= (t-r)*w
        else:
            factor *= w
        B += factor
    B = sp.Poly(B, t)
    assert B.degree() <= 3
    vector = dict(zip([12, 13, 23, 15, 25, 45], (w, *variables)))
    Bvec = sp.Matrix([B.nth(j) for j in range(4)])
    diff = w*Bvec-basis*sp.Matrix([vector.get(ij, 0) for ij in entries])
    vector.update(zip([14, 24, 34, 35], diff))
    matrix = alternating(vector)
    assert all(sp.expand(z) == 0 for z in basis*sp.Matrix([matrix[i, j] for i, j in indices])-w*Bvec)
    return poly, B, matrix, basis


def left_inverse(matrix):
    """Find R with R A = I over the prime field."""
    n, m = matrix.shape
    data = np.hstack([matrix, np.eye(n, dtype=np.int64)]) % PRIME
    for j in range(m):
        pivot = j+int(np.flatnonzero(data[j:, j])[0])
        data[[j, pivot]] = data[[pivot, j]]
        data[j] = data[j]*pow(int(data[j, j]), -1, PRIME) % PRIME
        col = data[:, j].copy()
        col[j] = 0
        data = (data-col[:, None]*data[j]) % PRIME
    ans = data[:m, m:]
    assert np.array_equal(ans@matrix % PRIME, np.eye(m))
    return ans


def coefficients(M, basis, precision):
    """Write each congruence relation as C(w)+A(w) (x_1,...,x_5)."""
    # Graph coordinates eliminate the six columns of the coordinate derivative.
    cols = np.zeros((precision, 6, 5, 5), dtype=np.int64)
    for i, j in indices:
        for (n, *powers), val in sp.Poly(M[i, j], w, *variables).terms():
            if n >= precision:
                continue
            assert sum(powers) <= 1
            col = powers.index(1)+1 if 1 in powers else 0
            cols[n, col, i, j] = int(val) % PRIME
    cols -= cols.swapaxes(-1, -2).copy()
    pi = np.zeros((precision, 4, 10), dtype=np.int64)
    pi[0] = np.array(basis.tolist(), dtype=np.int64)
    dw = np.zeros((precision, 10), dtype=np.int64)
    for l, (i, j) in enumerate(indices):
        for (n,), val in sp.Poly(M[i, j].diff(w), w).terms():
            if n < precision:
                dw[n, l] = int(val) % PRIME
    pi[:, :, 0] -= dw @ pi[0].T
    pi %= PRIME
    E = np.eye(25, dtype=np.int64).reshape(25, 5, 5)
    half = E[None, :, None] @ cols[:, None, :]
    change = half-half.swapaxes(-1, -2)
    change = np.stack([change[..., i, j] for i, j in indices], axis=-1)
    rel = np.zeros((precision, 25, 6, 4), dtype=np.int64)
    for n in range(precision):
        if np.any(pi[n]):
            rel[n:] += change[:precision-n] @ pi[n].T
    rel %= PRIME
    return rel[:, :, 1:].reshape(precision, 25, 20), rel[:, :, 0]


def multiply(A, B):
    """Matrix multiplication of truncated series, coefficient index first."""
    size = len(A)
    out = np.zeros((size, A.shape[1], B.shape[2]), dtype=np.int64)
    for d in range(size):
        if np.any(A[d]):
            out[d:] += A[d] @ B[:size-d]
    return out % PRIME


def quotient(M, basis, precision):
    A, C = coefficients(M, basis, precision)
    R = left_inverse(A[0])
    # Solve 20 of the linear relations for all x_i e_j in the four generators.
    Y = np.zeros((precision, 20, 4), dtype=np.int64)
    adj = R @ A % PRIME
    for d in range(precision):
        Y[d] = (-R@C[d]-sum((adj[i]@Y[d-i] for i in range(1, d+1)), start=0)) % PRIME
    assert np.all(Y[0] == 0)
    equations = (multiply(A, Y)+C) % PRIME
    actions = [Y[:, 4*i:4*i+4] for i in range(5)]
    rows = [equations]
    # Enforce the remaining relations and all commutators on the generators.
    for a0, a1 in combinations(actions, 2):
        rows.append((multiply(a0, a1)-multiply(a1, a0)) % PRIME)
    reduced = {}

    def add(vector):
        while np.any(vector):
            idx = int(np.flatnonzero(vector)[0])
            if idx not in reduced:
                reduced[idx] = vector*pow(int(vector[idx]), -1, PRIME) % PRIME
                return True
            vector = (vector-vector[idx]*reduced[idx]) % PRIME
        return False

    def absorb(arr):
        return [v for v in arr.transpose(1, 0, 2).reshape(-1, 4*precision) if add(v)]

    # R-linear span, closed under w and every x_i. All x_i act by matrices
    # divisible by w, so the quotient is already local at the origin.
    new = absorb(np.concatenate(rows, axis=1))
    while new:
        group = np.stack(new).reshape(-1, precision, 4).transpose(1, 0, 2)
        shifted = np.zeros_like(group)
        shifted[1:] = group[:-1]
        new = absorb(np.concatenate([shifted]+[multiply(group, Y0) for Y0 in actions], axis=1))
    length = 4*precision-len(reduced)
    assert all(k in reduced for k in range(4*precision-4, 4*precision))
    return length


def main():
    total = 0
    ranks = Counter()
    all_tags = list(cases(6))
    all_tags += [((2, "D", 7), (2, "D", 19), (1, "A", 1))]
    for tags in all_tags:
        _, _, M, basis = model(tags)
        mu = sum(invariants(tag)[0] for tag in tags)-1
        q = sum(invariants(tag)[1] for tag in tags)
        actual = quotient(M, basis, mu+2)
        assert actual == mu, (tags, mu, actual)
        ranks[q] += 1
        total += 1
    assert ranks[0] == 1 and ranks[1] == 2 and ranks[2] == 7
    print(f"{total} matrices on the seven partitions of 5, tangent dimensions checked modulo {PRIME}.")
    print("Table counts at ranks 0, 2, 4:", ranks[0], ranks[1], ranks[2])


if __name__ == "__main__":
    main()
