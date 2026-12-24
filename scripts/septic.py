"""Binary elimination for the degree (7,10) comparison. Python 3, NumPy."""
from itertools import combinations_with_replacement, product
import numpy as np
from chains import require, sequence
from incidence import curve, monomials


def insert(piv, row):
    """An integer stores the support of a row over F_2."""
    while row:
        lead = row.bit_length() - 1
        if lead not in piv:
            piv[lead] = row
            break
        row ^= piv[lead]


def binary_kernel(B, degree):
    """Return lists of monomial indices for the free-column kernel basis."""
    mon = monomials(degree)
    cols = []
    for m in mon:
        a = [1]
        for i in m:
            a = np.convolve(a, B[i]) % 2
        cols.append(a)
    matrix = np.stack(cols, axis=1)
    rows = [sum(int(x) << j for j, x in enumerate(row)) for row in matrix]
    piv = []
    for j in range(len(mon)):
        r = len(piv)
        i = next((i for i in range(r, len(rows)) if (rows[i] >> j) & 1), None)
        if i is None:
            continue
        piv.append(j)
        rows[i], rows[r] = rows[r], rows[i]
        for i in range(len(rows)):
            if i != r and (rows[i] >> j) & 1:
                rows[i] ^= rows[r]
    require(len(piv) == len(rows))
    basis = []
    for k in range(len(mon)):
        if k not in piv:
            v = [j for j, row in zip(piv, rows) if (row >> k) & 1] + [k]
            require(not np.any(matrix[:, v].sum(axis=1) % 2))
            basis.append(v)
    return basis


def residual():
    B = curve(10, sequence(3)) % 2
    index = {m: i for i, m in enumerate(monomials(7))}
    piv = {}
    for degree, factors in [(3, monomials(4)), (5, [(0, 0)])]:
        mon = monomials(degree)
        for v in binary_kernel(B, degree):
            for m in factors:
                insert(piv, sum(1 << index[tuple(sorted(m + mon[j]))] for j in v))
        require(len(piv) == (250 if degree == 3 else 259))
    print("Decic: rank 250 extended to 259 by x_0^2 times quintics")


def coefficients(A, W):
    # C[t] is the 22 by 4 coefficient matrix of a parameter monomial t.
    m = len(A)
    C = {t: np.zeros((22, 4), dtype=np.int64)
         for t in combinations_with_replacement(range(m), 3)}
    for j, basis in enumerate(W):
        for h in basis:
            i1, i2, i3 = monomials(3)[h]
            for u, v, w in product(range(m), repeat=3):
                C[tuple(sorted((u, v, w)))][:, j] ^= np.convolve(
                    np.convolve(A[u, i1], A[v, i2]), A[w, i3]) % 2
    return C


def rank_test(s, k, degree):
    seq = sequence(1)
    B = curve(10, seq) % 2
    W = binary_kernel(B, 3)
    A = np.stack([curve(7, seq) % 2 for _ in range(k+1)])
    C = coefficients(A, W)
    cols = {t: i for i, t in enumerate(combinations_with_replacement(range(k+1), degree))}
    n = 4*(s+1)
    dim = len(cols)*n
    piv = {}
    entries = {}
    for t, c in C.items():
        entries[t] = [sum(int(c[i-z, j]) << (z*4+j) for z in range(s+1)
                          for j in range(4) if 0 <= i-z < 22) for i in range(22+s)]
    for a in combinations_with_replacement(range(k+1), degree-3):
        # Distinct t give separate n-bit blocks in this row.
        terms = [(cols[tuple(sorted(t+a))]*n, vec) for t, vec in entries.items()]
        for i in range(22+s):
            insert(piv, sum(v[i] << shift for shift, v in terms))
    require(len(piv) == dim)
    print(f"Septic: syzygy degree {s}, P^{k}, degree {degree}, rank {dim}")


if __name__ == '__main__':
    residual()
    rank_test(1, 4, 12)
    rank_test(2, 2, 11)
