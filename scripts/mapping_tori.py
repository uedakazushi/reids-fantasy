"""Reproduce the width-245 construction in papers/mapping-tori.tex.

Run python3 scripts/mapping_tori.py with SymPy.  The enumeration uses integers.
The inputs come from the 125 quadrics in schoen.py and the pencil in elliptic.py.
"""
from collections import Counter
from itertools import product
from math import gcd

from sympy import Matrix, ones, zeros
from elliptic import B, I, L1, L2, Q, on_quadric, translation

K = 245
PERIOD = 224 * K
T = [47, 48, 3, 74, 28, 46, 55, 60, 105, 49, 75, 29,
     50, 21, 35, 88, 94, 112, 104, 101, 65, 124, 91, 93]
J = [0, 1, 2, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16]
R = 26
assert not set(J).intersection(T + on_quadric)
assert len(T) == len(set(T)) == 24 and len(set(J)) == len(J) == 16


def get_data(indices=J):
    """Signed coefficients. Verify all 125 intersection rows before reduction."""
    desired = Matrix([-Q[0, j] if j in I else Q[0, j] for j in on_quadric])
    divisor = desired.T * Q[B, on_quadric].inv() * Q[B, :]
    signs = [next(int(Q[r, j]) for r in B if Q[r, j]) if not divisor[j]
             else (1 if divisor[j] > 0 else -1) for j in range(125)]
    other = [j for j in range(125) if j not in T]
    d = 20*ones(125, 1) + L1 + L2 - Q[:, other]*Matrix([signs[j] for j in other])
    f = translation([-20, 20, 107, -107, -87, 87, 0, 0], 6)
    selected = Q[:, indices] * Matrix.diag(*[signs[j] for j in indices])
    mat = Q[B, T]
    assert mat.det(method='domain-ge') == -1
    rhs = Matrix.hstack(L1-L2, 52*L1-d, -f, -selected)
    c = mat.inv() * rhs[B, :]
    assert Q[:, T] * c == rhs and all(x.is_Integer for x in c)
    a = Matrix([-1, 1]).col_join(c[:, 0])
    v = Matrix([-52, 0]).col_join(c[:, 1])
    b = Matrix([[0, 0, -77672], [0, 0, 0]]).col_join(c[:, 2:5])
    z = zeros(2, len(indices)).col_join(c[:, 5:])
    assert a.dot(a) == K and a.dot(v) == 4952 and v.dot(v) == 106405
    assert all((u+t) % 2 == 1 for u, t in zip(v, a))
    assert list(a.T * b) == [-49, 0, 8213814]
    assert 4*(K*b[:, 2].dot(b[:, 2])-a.dot(b[:, 2])**2) == 19465279567776
    return a, v, b, z


def label(w, scaled):
    # scaled = K*q, so this and mu = (q-R+1)/8 mod 28 yield equivalent data.
    return min(w % K, -w % K), scaled % PERIOD


def enumerate_labels(a, v, z):
    """Evaluate quadratic polynomials on the Boolean cube, then recheck witnesses."""
    # Every n divisible by PERIOD gives the same residues as n=0.
    h = Matrix.hstack(v, 2*z)
    w = [int(x) for x in a.T * h]
    gram = K*h.T*h - (h.T*a)*(a.T*h)
    g = [[int(x) for x in row] for row in gram.tolist()]
    count = Counter()
    witness = {}
    for bits in product((0, 1), repeat=len(J)):
        support = [0]+[j+1 for j, x in enumerate(bits) if x]
        t = sum(w[j] for j in support)
        p = sum(g[i][j] for i in support for j in support)
        key = label(t, p)
        count[key] += 1
        witness.setdefault(key, sum(1 << (j-1) for j in support[1:]))
    assert sum(count.values()) == 65536 and len(count) == 3444
    assert Counter(k[0] for k in count) == {i: 28 for i in range(123)}
    # A fixed |w| leaves one residue for K*q modulo 8K.  All lifts occur.
    for r in range(123):
        assert {p for w0, p in count if w0 == r} == {
            (K*R-(r if r % 2 == K % 2 else r+K)**2+8*K*l) % PERIOD
            for l in range(28)}
    # Independent computation in Z^26.  Use the exterior square, not the Gram matrix.
    aa = list(map(int, a))
    hh = [[int(x) for x in row] for row in h.tolist()]
    for key, mask in witness.items():
        xx = [row[0] + sum(x for j, x in enumerate(row[1:]) if mask >> j & 1)
              for row in hh]
        t = sum(u*x for u, x in zip(aa, xx))
        p = sum((aa[i]*xx[j]-aa[j]*xx[i])**2 for i in range(R) for j in range(i))
        assert label(t, p) == key
    # Use a Gray code to make an orthogonal check for every mask.  Update
    # the vector in Z^26 and take the ordinary dot products from scratch.
    direct = Counter()
    current = [row[0] for row in hh]
    for i in range(1 << len(J)):
        if i:
            j = (i & -i).bit_length() - 1
            sign = 1 if ((i ^ (i >> 1)) >> j) & 1 else -1
            current = [x+sign*row[j+1] for x, row in zip(current, hh)]
        t = sum(u*x for u, x in zip(aa, current))
        direct[label(t, K*sum(x*x for x in current)-t*t)] += 1
    assert direct == count
    return count, witness


def main():
    a, v, b, z = get_data()
    count, witness = enumerate_labels(a, v+2*b[:, 0], z)
    special = (0, K*((R-K) % 224))
    assert special[1] == 1225
    mask = witness[special]
    chosen = [j for i, j in enumerate(J) if mask >> i & 1]
    x = v+2*b[:, 0]+2*z*Matrix([(mask >> i) & 1 for i in range(len(J))])
    assert x.dot(a) % K == 0
    q0 = x.dot(x)-(x.dot(a)//K)**2*K
    assert (q0-R+K) % 224 == 0
    assert ((3-2*R) % 48, (3-2*K) % 48) == (47, 41) and (R-K) % 24 != 0
    assert (min(count.values()), max(count.values()), count[special]) == (4, 38, 9)
    assert chosen == [2, 5, 6, 8, 11, 13, 14] and q0 == 5605
    for degree, expected in zip([5, 7, 35, 49, 245], [700, 72, 16, 12, 4]):
        shifts = {degree*j % 28 for j in range(28)}
        residues = {min(degree*j, -degree*j % K) for j in range(K//degree)}
        assert len(shifts)*len(residues) == expected
    print('Width:', K, 'R:', R, 'bits:', len(J))
    print('Masks:', sum(count.values()), 'labels:', len(count),
          'multiplicities min/max:', min(count.values()), max(count.values()))
    print('Labels per unsigned residue:', Counter(Counter(w for w, p in count).values()))
    print('Primitive power label:', special, 'witness:', chosen,
          'q(0):', q0, 'masks:', count[special])
    assert gcd(K, 4) == 1 and PERIOD == 54880
    print('For n = 54880*l, leading coefficient of 245q(n):', 19465279567776)


if __name__ == '__main__':
    main()
